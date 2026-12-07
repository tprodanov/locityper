use std::{
    path::Path,
    fmt::{self, Display, Formatter},
    cmp::{min, max, Reverse},
};
use smallvec::smallvec;
use htslib::{
    bcf::{
        self,
        Read, IndexedReader,
        record::{Record, GenotypeAllele},
    },
};
use crate::{
    err::{error, Error},
    algo::bisect,
    seq::{
        align::{self, RefEntry},
        interv::ReferenceRegion,
        wfa::Aligner,
    },
    ext::{
        opt::{With, Without},
        vec::gen_permutations,
    },
};
use super::{
    GQ_TAG, PS_TAG, SmallVec2,
    Variant, RefSeq,
};

#[derive(Clone, Debug)]
pub struct Params {
    pub sample: Option<String>,
    pub min_gq: i32,
    pub incorporate_len: u32,
}

impl Default for Params {
    fn default() -> Self {
        Self {
            sample: None,
            min_gq: 10,
            incorporate_len: 25,
        }
    }
}

/// Variants, groupped into blocks.
/// Variants from the same block are phased in respect to each other.
#[derive(Clone, Debug)]
pub struct VarBlocks {
    variants: Vec<Variant>,
    /// For each variant, stores it's block.
    variant_block: Vec<usize>,
    /// A block `i` combines variants `blocks[i].0..blocks[i].1`.
    /// During block construction there should always at least one (potentially empty) block.
    blocks: Vec<(usize, usize)>,
}

impl VarBlocks {
    #[inline]
    pub fn new_empty() -> Self {
        VarBlocks {
            variants: Vec::new(),
            variant_block: Vec::new(),
            blocks: Vec::new(),
        }
    }

    #[inline]
    fn new() -> Self {
        Self {
            variants: Vec::new(),
            variant_block: Vec::new(),
            blocks: vec![(0, 0)],
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.variants.is_empty()
    }

    #[inline]
    fn last_block_empty(&self) -> bool {
        let last_block = *self.blocks.last().unwrap();
        last_block.0 == last_block.1
    }

    #[inline]
    fn new_block(&mut self) {
        if !self.last_block_empty() {
            let n = self.variants.len();
            self.blocks.push((n, n));
        }
    }

    #[inline]
    fn push_variant(&mut self, var: Variant) {
        self.variants.push(var);
        let block_i = self.blocks.len() - 1;
        self.variant_block.push(block_i);
        self.blocks[block_i].1 = self.variants.len();
    }

    #[inline]
    fn pop_last_if_empty(&mut self) {
        if self.last_block_empty() {
            self.blocks.pop();
        }
    }
}

impl Display for VarBlocks {
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        for (i, &(start, end)) in self.blocks.iter().enumerate() {
            if i > 0 {
                writeln!(f)?;
            }
            write!(f, "Block #{}, {} variant(s)", i, end - start)?;
            for var in &self.variants[start..end] {
                write!(f, "\n    {}", var)?;
            }
        }
        Ok(())
    }
}

/// Process cluster of overlapping variants.
/// This skips homozygous reference variants,
/// and constructs `Variant`s with consensus sequences for each non-overlapping region.
fn process_cluster(
    variants: &[Variant],
    ref_seq: RefSeq,
    blocks: &mut VarBlocks,
    min_gq: i32,
    ploidy: usize,
) {
    #[inline]
    fn extend_haplotypes(haplotypes: &mut [Vec<u8>], ends: &mut [u32], up_to: u32, ref_seq: RefSeq) {
        for (hap, end) in itertools::izip!(haplotypes, ends) {
            if *end < up_to {
                hap.extend_from_slice(ref_seq.get(*end, up_to));
                *end = up_to;
            }
        }
    }

    #[inline]
    fn reset_positions(pos: u32, start: &mut u32, ends: &mut [u32], max_end: &mut u32, effect_end: &mut u32) {
        *start = pos;
        ends.fill(pos);
        *max_end = pos;
        *effect_end = pos;
    }

    #[inline]
    fn construct_variant(start: u32, end: u32, genotype_qual: i32, ref_seq: RefSeq, haplotypes: &[Vec<u8>]) -> Variant {
        let mut variant = Variant::new(start, end, ref_seq.get(start, end).to_vec());
        for hap in haplotypes {
            variant.add_haplotype(hap, true);
        }
        variant.set_genotype_qual(genotype_qual);
        variant
    }

    let mut start = variants[0].start();
    let mut ends: SmallVec2<u32> = smallvec![start; ploidy];
    let mut max_end = start;
    // Reference start + alt length.
    let mut effect_end = start;
    let mut haplotypes: SmallVec2<Vec<u8>> = smallvec![Vec::new(); ploidy];
    let mut genotype_qual = i32::MAX;
    let mut all_ref = true;

    for variant in variants {
        if variant.homozygous_reference() { continue };

        all_ref = false;
        let curr_start = variant.start();
        let curr_end = variant.end();
        if start == max_end {
            // Between last recorded variant and this position there was no variation, moving start position.
            reset_positions(curr_start, &mut start, &mut ends, &mut max_end, &mut effect_end);
        } else if effect_end <= curr_start {
            // There is a reference gap between haplotypes, splitting into multiple variants.
            if genotype_qual >= min_gq {
                extend_haplotypes(&mut haplotypes, &mut ends, max_end, ref_seq);
                blocks.push_variant(construct_variant(start, max_end, genotype_qual, ref_seq, &haplotypes));
            }
            haplotypes.iter_mut().for_each(Vec::clear);
            reset_positions(curr_start, &mut start, &mut ends, &mut max_end, &mut effect_end);
            genotype_qual = i32::MAX;
        } else {
            // There is a variant in progress, extending some haplotypes up to `curr_start`.
            extend_haplotypes(&mut haplotypes, &mut ends, curr_start, ref_seq);
            max_end = max_end.max(curr_start);
            effect_end = effect_end.max(curr_start);
        }

        genotype_qual = genotype_qual.min(variant.genotype_qual());
        for (allele_ix, end, hap) in itertools::izip!(variant.genotype_iter(), &mut ends, &mut haplotypes) {
            if allele_ix != 0 {
                if *end != curr_start {
                    log::warn!("Cannot reconcile overlapping variants, skipping some this variant.");
                    reset_positions(curr_end, &mut start, &mut ends, &mut max_end, &mut effect_end);
                    haplotypes.iter_mut().for_each(Vec::clear);
                    genotype_qual = i32::MAX;
                    break;
                }
                let allele_seq = &variant.alleles[allele_ix];
                hap.extend_from_slice(allele_seq);
                *end = curr_end;
                max_end = max_end.max(curr_end);
                effect_end = effect_end.max(max_end).max(curr_start + allele_seq.len() as u32);
            }
        }
    }
    if start != max_end && genotype_qual >= min_gq {
        extend_haplotypes(&mut haplotypes, &mut ends, max_end, ref_seq);
        blocks.push_variant(construct_variant(start, max_end, genotype_qual, ref_seq, &haplotypes));
    } else if all_ref {
        let mut end = start;
        let mut genotype_qual = i32::MAX;
        for var in variants {
            end = end.max(var.end());
            genotype_qual = genotype_qual.min(var.genotype_qual());
        }
        if genotype_qual >= min_gq {
            let mut variant = Variant::new(start, end, ref_seq.get(start, end).to_vec());
            variant.genotype_mut().resize(ploidy, GenotypeAllele::Phased(0));
            variant.set_genotype_qual(genotype_qual);
            blocks.push_variant(variant);
        }
    }
}

/// Calculates approximate effect end of a variant.
/// It is calculated by adding at most 5 bp to the reference end position, if alt allele is an insertion.
fn effect_end(variant: &Variant) -> u32 {
    /// For insertions, extend end position by at most this size.
    const EFFECT_PADDING: u32 = 5;
    min(variant.start() + variant.max_len(), variant.end() + EFFECT_PADDING)
}

struct Cluster {
    last_end: u32,
    /// Does this cluster connect to the previous one via phase blocks?
    connects_back: bool,
    /// Same with the next block.
    connects_forward: bool,
    /// Overlapping variants in this cluster.
    variants: Vec<Variant>,
}

impl Cluster {
    fn new() -> Self {
        Self {
            last_end: 0,
            connects_back: true,
            connects_forward: true,
            variants: Vec::new(),
        }
    }

    fn push(&mut self, variant: Variant, current_phase_block: &mut Option<i32>) {
        if !variant.homozygous() {
            match (*current_phase_block, variant.phase_block()) {
                (Some(curr_ps), Some(rec_ps)) => {
                    if curr_ps != rec_ps {
                        self.connects_back = false;
                        // If there is phase mismatch, connect forward only if this is the first variant of the cluster.
                        self.connects_forward &= self.variants.is_empty();
                    }
                }
                (Some(_), None) => {
                    self.connects_back = false;
                    self.connects_forward = false;
                }
                (None, Some(_)) => {
                    self.connects_back = false;
                }
                (None, None) => {
                    self.connects_back &= variant.phased;
                    self.connects_forward &= variant.phased;
                }
            }
            *current_phase_block = variant.phase_block();
        }
        self.last_end = self.last_end.max(effect_end(&variant));
        self.variants.push(variant);
    }

    #[inline]
    fn reset(&mut self) {
        self.connects_back = true;
        self.connects_forward = true;
        self.variants.clear();
        // Do not reset last_end because they will be updated on push.
    }

    fn save(&mut self,
        blocks: &mut VarBlocks,
        ref_region: &ReferenceRegion,
        ref_seq: RefSeq,
        min_gq: i32,
        ploidy: usize,
    ) {
        let Some(first_variant) = self.variants.first() else { return };
        if first_variant.start() < ref_region.start() || self.last_end > ref_region.end() {
            self.reset();
            return;
        }

        if !self.connects_back {
            blocks.new_block();
        }
        if self.variants.len() == 1 {
            let variant = self.variants.pop().expect("Length is exactly 1");
            if variant.genotype_qual() >= min_gq {
                blocks.push_variant(variant);
            }
        } else {
            process_cluster(&self.variants, ref_seq, blocks, min_gq, ploidy);
        }
        if !self.connects_forward {
            blocks.new_block();
        }
        self.reset();
    }
}

/// Pre-loads contig lengths from the VCF file in O(n).
fn load_contig_lengths(header: &bcf::header::HeaderView) -> Vec<Option<u32>> {
    let mut lengths = Vec::new();
    for record in header.header_records() {
        if let bcf::header::HeaderRecord::Contig { key, values } = record {
            let Some(contig_len_str) = values.get("length") else { continue };
            let Ok(contig_len) = contig_len_str.parse() else {
                log::warn!("Cannot parse contig length in the VCF file");
                continue
            };
            let Ok(rid) = header.name2rid(key.as_bytes()) else {
                log::warn!("Cannot fully parse VCF header");
                continue
            };
            lengths.resize(max(lengths.len(), rid as usize + 1), None);
            lengths[rid as usize] = Some(contig_len);
        }
    }
    lengths
}

/// Previously called VCF file.
pub struct HintVcf {
    vcf: IndexedReader,
    sample: String,
    sample_id: usize,
    contig_lengths: Vec<Option<u32>>,
    gq_type: bcf::header::TagType,
    has_ps: bool,
    params: Params,
}

impl HintVcf {
    pub fn new(filename: impl AsRef<Path>, params: Params) -> crate::Result<Self> {
        let filename = filename.as_ref();
        let vcf = IndexedReader::from_path(filename)?;
        let header = vcf.header();
        let sample_id = match &params.sample {
            Some(name) => header.sample_id(name.as_bytes())
                .ok_or_else(|| error!(InvalidInput, "Sample {} not found in `{}`", name, filename.display()))?,
            None if header.sample_count() == 1 => 0,
            None => return Err(error!(InvalidInput,
                "VCF `{}` has more than one sample, please specify via --hint-sample", filename.display())),
        };
        let sample = String::from_utf8(header.id_to_sample(bcf::header::Id(sample_id as u32)))
            .map_err(|_| Error::utf8("sample name", &header.id_to_sample(bcf::header::Id(sample_id as u32))))?;
        let (gq_type, gq_length) = header.format_type(GQ_TAG)
            .map_err(|_| error!(InvalidInput, "Input VCF must have genotype qualities (GQ format field)"))?;
        if gq_type != bcf::header::TagType::Float && gq_type != bcf::header::TagType::Integer {
            return Err(error!(InvalidInput, "Genotype quality (GQ) must be float or integer"));
        } else if gq_length != bcf::header::TagLength::Fixed(1) {
            return Err(error!(InvalidInput, "Genotype quality (GQ) must have Number=1 in the header"));
        }
        let has_ps = matches!(header.format_type(PS_TAG), Ok((bcf::header::TagType::Integer, _)));
        let contig_lengths = load_contig_lengths(vcf.header());
        Ok(Self { vcf, sample, sample_id, contig_lengths, gq_type, has_ps, params })
    }

    pub fn get_chrom_len(&self, name: &str) -> Option<u32> {
        self.vcf.header().name2rid(name.as_bytes())
            .ok()
            .and_then(|rid| self.contig_lengths.get(rid as usize).copied().flatten())
    }

    pub fn sample(&self) -> &str {
        &self.sample
    }

    pub fn fetch_blocks(
        &mut self,
        ref_region: &ReferenceRegion,
        ref_seq: &[u8],
        ploidy: usize,
    ) -> crate::Result<VarBlocks> {
        let mut blocks = VarBlocks::new();
        let mut cluster = Cluster::new();

        let chrom = ref_region.chrom();
        let rid = self.vcf.header().name2rid(chrom.as_bytes())
            .map_err(|_| error!(RuntimeError, "Cannot find chromosome {} in the hint VCF file", chrom))?;
        self.vcf.fetch(rid, u64::from(ref_region.start()), Some(u64::from(ref_region.end())))
            .map_err(|_| error!(RuntimeError, "Cannot fetch region {} in the hint VCF file", ref_region))?;
        let sample_id = self.sample_id;
        let gq_type = self.gq_type;
        let has_ps = self.has_ps;
        let min_gq = self.params.min_gq;
        let ref_seq = RefSeq::new(ref_region.start(), ref_seq);
        let mut phase_block = None;
        let mut unknown_allele = 0;
        let mut incorrect_ploidy = 0;
        let mut missing_seq = 0;
        let mut symbolic_alleles = 0;

        for item in self.vcf.records() {
            let record = item.map_err(|e| error!(ParsingError, "Error parsing VCF file ({})", e))?;
            let Some(variant) = Variant::from_record(&record, sample_id, gq_type, has_ps, ploidy,
                    &mut unknown_allele, &mut incorrect_ploidy, &mut missing_seq, &mut symbolic_alleles)?
                else { continue };
            if cluster.last_end <= variant.start() {
                cluster.save(&mut blocks, ref_region, ref_seq, min_gq, ploidy);
            }
            cluster.push(variant, &mut phase_block);
        }
        cluster.save(&mut blocks, ref_region, ref_seq, min_gq, ploidy);
        blocks.pop_last_if_empty();

        if incorrect_ploidy > 0 || missing_seq > 0 || symbolic_alleles > 0 {
            log::warn!("    skipped hint-vcf records: {} (unknown genotype), {} (incorrect ploidy), \
                {} (unknown nucleotides), {} (symbolic alleles)",
                unknown_allele, incorrect_ploidy, missing_seq, symbolic_alleles);
        }
        Ok(blocks)
    }
}

fn consensus_sequences<'a>(
    variants: &[Variant],
    ref_seq: RefSeq,
    start: u32,
    end: u32,
    output: &mut [Vec<u8>],
) {
    let mut last_end = start;
    output.iter_mut().for_each(Vec::clear);
    for var in variants {
        let between_seq = ref_seq.get(last_end, var.start());
        for (consensus, hap) in itertools::izip!(output.iter_mut(), var.haplotypes()) {
            consensus.extend_from_slice(between_seq);
            consensus.extend_from_slice(hap);
        }
        last_end = var.end();
    }
    if last_end < end {
        let between_seq = ref_seq.get(last_end, end);
        for consensus in output {
            consensus.extend_from_slice(between_seq);
        }
    }
}

struct Buffers {
    ploidy: usize,
    haplotypes: Vec<Vec<u8>>,
    kmers: Vec<(u32, u64)>,
    kmer_matches: Vec<(u32, u32)>,
    scores: Vec<i32>,
    /// Vector 0..ploidy, used for generating permutations.
    zero_to_ploidy: Vec<usize>,

    match_buffer1: Vec<u32>,
    match_buffer2: Vec<Option<u32>>,
}

impl Buffers {
    fn new(ploidy: usize) -> Self {
        Self {
            ploidy,
            haplotypes: vec![Vec::new(); 2 * ploidy],
            kmers: Vec::new(),
            kmer_matches: Vec::new(),
            scores: Vec::with_capacity(ploidy * ploidy),
            zero_to_ploidy: (0..ploidy).collect(),
            match_buffer1: Vec::new(),
            match_buffer2: Vec::new(),
        }
    }
}

const MAX_GAP: With<u32> = With(200);

/// Aligns two consensus haplotypes to figure out phasing. Returns alignment score.
fn align_consensuses_from_backbone(
    buffers: &mut Buffers,
    aligner: &Aligner,
) {
    // Need to change `kmers_buffer` second argument type if this value is increased.
    const BACKBONE_K: u8 = 31;
    let kmers: Vec<_> = buffers.haplotypes.iter()
        .map(|seq| align::precompute_kmers(seq, BACKBONE_K, &mut buffers.kmers)).collect();
    let (seqs1, seqs2) = buffers.haplotypes.split_at(buffers.ploidy);
    let (kmers1, kmers2) = kmers.split_at(buffers.ploidy);
    for (seq1, seq1_kmers) in itertools::izip!(seqs1, kmers1) {
        for (seq2, seq2_kmers) in itertools::izip!(seqs2, kmers2) {
            align::get_kmer_matches(seq1_kmers, seq2_kmers, &mut buffers.kmer_matches);
            let score = align::align_from_backbone(aligner, RefEntry::only_seq(seq1), RefEntry::only_seq(seq2),
                &buffers.kmer_matches, u32::from(BACKBONE_K), MAX_GAP.0, Without)
                .expect("Could not align consensus haplotypes");
            buffers.scores.push(score);
        }
    }
}

/// New-to-old convertion: `conv[locityper_haplotype] = hint_haplotype`, if phasing is possible.
type Phasing = Option<SmallVec2<usize>>;

/// Identify, which of the hint haplotypes is more similar to which of the Locityper haplotypes.
fn phase_block(
    locityper_variants: &[Variant],
    hint_variants: &[Variant],
    ref_seq: RefSeq,
    aligner: &Aligner,
    buffers: &mut Buffers,
) -> Phasing {
    eprintln!("=== Phasing next block ===");
    eprintln!("Locityper variants:");
    for var in locityper_variants {
        eprintln!("    {}", var);
    }
    eprintln!("Hint variants:");
    for var in hint_variants {
        eprintln!("    {}", var);
    }
    // Returns None if there were no heterozygous variants, so there is nothing to phase.
    let het_i = hint_variants.iter().position(|var| !var.homozygous())?;
    let het_j = hint_variants.iter().rposition(|var| !var.homozygous()).unwrap();
    let hint_variants2 = &hint_variants[het_i..=het_j];
    let mut het_start = hint_variants2.first().unwrap().start();
    let mut het_end = hint_variants2.last().unwrap().end();
    // Returns None if no Locityper variants in the heterozygous region.
    let lt_i = locityper_variants.iter().position(|var| het_start < var.end())?;
    let lt_j = locityper_variants.iter().rposition(|var| var.start() < het_end).unwrap();
    if lt_i > lt_j {
        eprintln!("    No Locityper variants in the heterozygous region");
        return None;
    }
    let locityper_variants2 = &locityper_variants[lt_i..=lt_j];
    if locityper_variants2.iter().all(|var| var.homozygous()) {
        eprintln!("    All Locityper variants are homozygous");
        return None;
    }

    het_start = het_start.min(locityper_variants2.first().unwrap().start());
    het_end = het_end.max(locityper_variants2.last().unwrap().end());

    let ploidy = buffers.ploidy;
    let (lt_haps, hint_haps) = buffers.haplotypes.split_at_mut(ploidy);
    consensus_sequences(locityper_variants2, ref_seq, het_start, het_end, lt_haps);
    consensus_sequences(hint_variants2, ref_seq, het_start, het_end, hint_haps);

    buffers.scores.clear();
    let max_len = buffers.haplotypes.iter().map(Vec::len).max().unwrap();
    eprintln!("    Haplotypes (max len {}):", max_len);
    for seq in &buffers.haplotypes {
        eprintln!("        {}", std::str::from_utf8(seq).unwrap());
    }
    const BACKBONE_THRESH: usize = 512;
    if max_len >= BACKBONE_THRESH {
        align_consensuses_from_backbone(buffers, aligner);
    } else {
        let (seqs1, seqs2) = buffers.haplotypes.split_at(ploidy);
        for seq1 in seqs1 {
            for seq2 in seqs2 {
                let score = aligner.smart_align(seq1, 0, seq1.len() as u32, seq2, 0, seq2.len() as u32,
                    MAX_GAP, Without);
                buffers.scores.push(score);
            }
        }
    }
    eprintln!("    Alignment scores {:?}", buffers.scores);
    let mut best: SmallVec2<usize> = smallvec![0; ploidy];
    let mut best_score = i32::MIN;
    let mut second_best = i32::MIN;
    gen_permutations(&buffers.zero_to_ploidy,
        |permutation| {
            let score: i32 = permutation.iter().enumerate().map(|(i, &j)| buffers.scores[i * ploidy + j]).sum();
            if score > best_score {
                (second_best, best_score) = (best_score, score);
                best.copy_from_slice(permutation);
            } else if score > second_best {
                second_best = score;
            }
        });
    // Best should be at 5% better than the second best.
    const MIN_DIFF: f32 = 0.05;
    // second - best because divisor is always negative, so need to change sign.
    let good_enough = second_best < 0 && (second_best - best_score) as f32 / second_best as f32 >= MIN_DIFF;
    eprintln!("    Best = {}, second = {}, Final phasing: {:?}", best_score, second_best, good_enough.then_some(&best));
    good_enough.then_some(best)
}

/// Tries to identify relations between Locityper and Hint haplotypes for each variant block.
/// Returns phasings and phase block identificator for each subregion.
fn phase_blocks(
    locityper_variants: &[Variant],
    blocks: &VarBlocks,
    ref_seq: RefSeq,
    buffers: &mut Buffers,
) -> Vec<(Phasing, Option<i32>)> {
    if buffers.ploidy < 2 {
        return vec![(None, None); blocks.blocks.len()];
    }
    const ALIGNER_ACCURACY: u8 = 6;
    const ALIGNER_BAND: Option<i32> = Some(20);
    let aligner = Aligner::new(Default::default(), ALIGNER_ACCURACY, ALIGNER_BAND, false);
    let n = locityper_variants.len();
    let mut block_phases = Vec::with_capacity(blocks.blocks.len());
    for &(start_ix, end_ix) in &blocks.blocks {
        let block_variants = &blocks.variants[start_ix..end_ix];
        let start = block_variants.first().unwrap().start;
        let end = block_variants.last().unwrap().end;
        let i = bisect::right_by(&locityper_variants, |var| var.end().cmp(&start));
        let j = bisect::position_of(&locityper_variants, |var| end <= var.start(), i, n);
        let phasing = if i < j {
            phase_block(&locityper_variants[i..j], block_variants, ref_seq, &aligner, buffers)
        } else { None };
        // If there is more than 1 variant, use the position of the first variant as phase identificator
        // (+1 if the same as the start of the region).
        let block_phase_set = (end_ix - start_ix > 1).then_some(start as i32 + 1 + i32::from(start == ref_seq.start()));
        // If there is phasing, replace phase identificator with the start of the region,
        // otherwise, use block phase id.
        let phase_set = phasing.as_ref().map(|_| ref_seq.start() as i32 + 1).or(block_phase_set);
        block_phases.push((phasing, phase_set));
    }
    block_phases
}

fn add_locityper_variants(
    locityper_variants: &[Variant],
    region_start: i32,
    new_variants: &mut Vec<Variant>,
    source: u8,
) {
    eprintln!("Saving Locityper variants");
    for var in locityper_variants {
        let mut new_var = var.clone();
        new_var.custom_data_mut().clear();
        new_var.custom_data_mut().push(source);
        new_var.set_phase_block(Some(region_start));
        eprintln!("    {}", new_var);
        new_variants.push(new_var);
    }
}

fn add_hint_variants(
    blocks: &VarBlocks,
    i: usize,
    j: usize,
    block_phases: &[(Phasing, Option<i32>)],
    new_variants: &mut Vec<Variant>,
) {
    eprintln!("Saving Pangenie variants");
    for (var, &var_block) in itertools::izip!(&blocks.variants[i..j], &blocks.variant_block[i..j]) {
        if var.homozygous_reference() {
            eprintln!("    Skipping homozygous reference variant {}", var);
            continue;
        }
        let mut new_var = var.clone();
        new_var.custom_data_mut().clear();
        new_var.custom_data_mut().push(b'h');

        let (phasing, phase_set) = &block_phases[var_block];
        if let Some(conversion) = &phasing {
            eprintln!("    Apply phasing {:?} to {}", conversion, var);
            new_var.apply_phasing(conversion);
        } else if phase_set.is_none() && !new_var.homozygous() {
            new_var.make_unphased();
        }
        new_var.set_phase_block(if new_var.phased() { *phase_set } else { None });
        eprintln!("    {}", new_var);
        new_variants.push(new_var);
    }
}

fn reconcile_overlapping(
    locityper_variants: &[Variant],
    blocks: &VarBlocks,
    i: usize,
    j: usize,
    region_start: i32,
    block_phases: &[(Phasing, Option<i32>)],
    new_variants: &mut Vec<Variant>,
    trust_len: u32,
    buffers: &mut Buffers,
) {
    // [NOTE] Can make more complicated later.
    let hint_variants = &blocks.variants[i..j];
    eprintln!("Reconciling variants:");
    for var in locityper_variants {
        eprintln!(" L: {}", var);
    }
    for var in hint_variants {
        eprintln!(" P: {}", var);
    }
    let sum_max_len: u32 = itertools::chain!(locityper_variants, hint_variants).map(|var| var.max_len()).sum();
    if sum_max_len > trust_len << 1 {
        // Region too big, use Locityper variants.
        add_locityper_variants(locityper_variants, region_start, new_variants, b'l');
    } else if locityper_variants.len() == 1 && hint_variants.len() == 1
        && let locityper_var = locityper_variants.first().unwrap() && let hint_var = hint_variants.first().unwrap()
        && locityper_var.matches_another(hint_var, &mut buffers.match_buffer1, &mut buffers.match_buffer2)
    {
        add_locityper_variants(locityper_variants, region_start, new_variants, b'b');
    } else {
        add_hint_variants(blocks, i, j, block_phases, new_variants);
    }
}

fn combine_variants(
    locityper_variants: &[Variant],
    blocks: &VarBlocks,
    region_start: i32,
    block_phases: &[(Phasing, Option<i32>)],
    trust_len: u32,
    buffers: &mut Buffers,
) -> Vec<Variant> {
    let mut new_variants = Vec::new();
    let n = locityper_variants.len();
    let hint_variants = &blocks.variants;
    let m = hint_variants.len();
    let mut i1 = 0;
    let mut i2 = 0;
    while i1 < n || i2 < m {
        let mut j1 = i1;
        let mut j2 = i2;
        let range1 = locityper_variants.get(i1).map(|v| (v.start(), Reverse(effect_end(v))));
        let range2 = hint_variants.get(i2).map(|u| (u.start(), Reverse(effect_end(u))));
        // [RUSTVER] Can use `Option::reduce` once stabilized.
        let min_range = match (range1, range2) {
            (Some(r1), Some(r2)) => min(r1, r2),
            (Some(r1), None) => r1,
            (None, Some(r2)) => r2,
            (None, None) => unreachable!(),
        };
        let mut end = min_range.1.0; // Second element, then extract from Reverse.

        loop {
            if let Some(v) = locityper_variants.get(j1) && v.start() < end {
                j1 += 1;
                end = max(end, effect_end(v));
            } else if let Some(u) = hint_variants.get(j2) && u.start() < end {
                j2 += 1;
                end = max(end, effect_end(u));
            } else {
                break;
            }
        }

        if i1 == j1 {
            add_hint_variants(&blocks, i2, j2, block_phases, &mut new_variants);
        } else if i2 == j2 {
            add_locityper_variants(&locityper_variants[i1..j1], region_start, &mut new_variants, b'l');
        } else {
            reconcile_overlapping(&locityper_variants[i1..j1], &blocks, i2, j2,
                region_start, block_phases, &mut new_variants, trust_len, buffers);
        }
        i1 = j1;
        i2 = j2;
    }
    new_variants
}

/// Combine Locityper variants with variant blocks from the hint VCF.
pub fn combine(
    locityper_variants: &[Variant],
    blocks: &VarBlocks,
    ref_region: &ReferenceRegion,
    ref_seq: &[u8],
    ploidy: usize,
    trust_len: u32,
) -> crate::Result<Vec<Variant>> {
    let mut buffers = Buffers::new(ploidy);
    let ref_seq = RefSeq::new(ref_region.start(), ref_seq);
    let block_phases = phase_blocks(locityper_variants, blocks, ref_seq, &mut buffers);
    let new_vars = combine_variants(locityper_variants, blocks, ref_seq.start() as i32, &block_phases, trust_len,
        &mut buffers);
    Ok(new_vars)
}

pub fn process_custom_data(record: &mut Record, custom_data: &[u8]) -> crate::Result<()> {
    if let Some(&source_char) = custom_data.first() {
        let source = match source_char {
            b'l' => "locityper",
            b'h' => "hint",
            b'b' => "locityper+hint",
            _ => panic!("Unexpected custom data (first character {})", source_char as char),
        };
        record.push_format_string(b"source", &[source.as_bytes()])?;
    }
    Ok(())
}
