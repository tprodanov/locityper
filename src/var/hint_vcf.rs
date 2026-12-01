use std::{
    path::Path,
    fmt::{self, Display, Formatter},
    cmp::max,
};
use smallvec::{smallvec, SmallVec};
use htslib::{
    bcf::{
        self,
        Read, IndexedReader,
        record::{Record, Genotype, GenotypeAllele},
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
    ext::opt::{With, Without},
};
use super::{
    GQ_TAG, PS_TAG, SmallVec2,
    Variant, RefSeq,
};

#[derive(Clone, Debug)]
pub struct Params {
    pub sample: Option<String>,
    pub min_gq: i32,
    pub max_len: u32,
}

impl Default for Params {
    fn default() -> Self {
        Self {
            sample: None,
            min_gq: 10,
            max_len: 50,
        }
    }
}

/// Variants, groupped into blocks.
/// Variants from the same block are phased in respect to each other.
#[derive(Clone, Debug)]
pub struct VarBlocks {
    variants: Vec<Variant>,
    /// A block `i` combines variants `blocks[i].0..blocks[i].1`.
    /// During block construction there should always at least one (potentially empty) block.
    blocks: Vec<(usize, usize)>,
}

impl VarBlocks {
    #[inline]
    pub fn new_empty() -> Self {
        VarBlocks {
            variants: Vec::new(),
            blocks: Vec::new(),
        }
    }

    #[inline]
    fn new() -> Self {
        Self {
            variants: Vec::new(),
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
        self.blocks.last_mut().unwrap().1 = self.variants.len();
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
    max_len: u32,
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

    for variant in variants {
        if variant.homozygous_reference() { continue };

        let curr_start = variant.start();
        let curr_end = variant.end();
        if start == max_end {
            // Between last recorded variant and this position there was no variation, moving start position.
            reset_positions(curr_start, &mut start, &mut ends, &mut max_end, &mut effect_end);
        } else if effect_end <= curr_start {
            // There is a reference gap between haplotypes, splitting into multiple variants.
            if genotype_qual >= min_gq && effect_end - start <= max_len {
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
    if start != max_end && genotype_qual >= min_gq && effect_end - start <= max_len {
        extend_haplotypes(&mut haplotypes, &mut ends, max_end, ref_seq);
        blocks.push_variant(construct_variant(start, max_end, genotype_qual, ref_seq, &haplotypes));
    }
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
        self.last_end = self.last_end.max(variant.start() + variant.max_len());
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
        max_len: u32,
        ploidy: usize,
    ) {
        let Some(first_variant) = self.variants.first() else { return };
        if (first_variant.start()) < ref_region.start() || self.last_end > ref_region.end() {
            self.reset();
            return;
        }

        if !self.connects_back {
            blocks.new_block();
        }
        if self.variants.len() == 1 {
            let variant = self.variants.pop().expect("Length is exactly 1");
            if variant.max_len() <= max_len && variant.genotype_qual() >= min_gq {
                blocks.push_variant(variant);
            }
        } else {
            process_cluster(&self.variants, ref_seq, blocks, min_gq, max_len, ploidy);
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
        let params = self.params.clone();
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
                cluster.save(&mut blocks, ref_region, ref_seq, params.min_gq, params.max_len, ploidy);
            }
            cluster.push(variant, &mut phase_block);
        }
        cluster.save(&mut blocks, ref_region, ref_seq, params.min_gq, params.max_len, ploidy);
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
}

impl Buffers {
    fn new(ploidy: usize) -> Self {
        Self {
            ploidy,
            haplotypes: vec![Vec::new(); 2 * ploidy],
            kmers: Vec::new(),
            kmer_matches: Vec::new(),
            scores: Vec::with_capacity(ploidy * ploidy),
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

/// Identify, which of the hint haplotypes is more similar to which of the Locityper haplotypes.
/// Returns conversion: `conv[hint_haplotype] = locityper_haplotype`, if phasing is possible.
fn phase_block(
    locityper_variants: &[Variant],
    block_variants: &[Variant],
    ref_seq: RefSeq,
    aligner: &Aligner,
    buffers: &mut Buffers,
) -> Option<SmallVec2<usize>> {
    // Returns None if there were no heterozygous variants, so there is nothing to phase.
    let het_i = block_variants.iter().position(|var| !var.homozygous())?;
    let het_j = block_variants.iter().rposition(|var| !var.homozygous()).unwrap();
    let hint_variants = &block_variants[het_i..=het_j];
    let mut het_start = hint_variants.first().unwrap().start();
    let mut het_end = hint_variants.last().unwrap().end();
    // Returns None if no Locityper variants in the heterozygous region.
    let lt_i = locityper_variants.iter().position(|var| het_start < var.end())?;
    let lt_j = locityper_variants.iter().rposition(|var| var.start() < het_end).unwrap();
    if lt_i > lt_j {
        eprintln!("    No Locityper variants in the heterozygous region");
        return None;
    }
    let lt_variants = &locityper_variants[lt_i..=lt_j];
    if lt_variants.iter().all(|var| var.homozygous()) {
        eprintln!("    All Locityper variants are homozygous");
        return None;
    }

    het_start = het_start.min(lt_variants.first().unwrap().start());
    het_end = het_end.max(lt_variants.last().unwrap().end());

    let (lt_haps, hint_haps) = buffers.haplotypes.split_at_mut(buffers.ploidy);
    consensus_sequences(lt_variants, ref_seq, het_start, het_end, lt_haps);
    consensus_sequences(hint_variants, ref_seq, het_start, het_end, hint_haps);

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
        let (seqs1, seqs2) = buffers.haplotypes.split_at(buffers.ploidy);
        for seq1 in seqs1 {
            for seq2 in seqs2 {
                let score = aligner.smart_align(seq1, 0, seq1.len() as u32, seq2, 0, seq2.len() as u32,
                    MAX_GAP, Without);
                buffers.scores.push(score);
            }
        }
    }
    eprintln!("    Alignment scores {:?}", buffers.scores);
    None
}

fn process_block(
    // block_ps: Option<i32>,
    locityper_variants: &[Variant],
    block_variants: &[Variant],
    ref_seq: RefSeq,
    aligner: &Aligner,
    new_variants: &mut Vec<Variant>,
    buffers: &mut Buffers,
) -> crate::Result<()> {
    eprintln!("=== Processing next block ===");
    eprintln!("Locityper variants:");
    for var in locityper_variants {
        eprintln!("    {}", var);
    }
    eprintln!("Hint variants:");
    for var in block_variants {
        eprintln!("    {}", var);
    }
    if locityper_variants.is_empty() {
        eprintln!("  * Case A: No Locityper variants");
        // Case 1: No Locityper records.
        // for var in block_variants.iter().filter(|var| !var.homozygous_reference()) {
        //     new_records.push(var.create_record(writer)?);
        // }
        // [TODO] Simply copy variants.
        return Ok(());
    }
    eprintln!("  * Case B: There are Locityper variants");
    let phasing = phase_block(locityper_variants, block_variants, ref_seq, aligner, buffers);
    eprintln!("=-= Identified phasing: {:?}", phasing);
    Ok(())
}

/// Combine Locityper variants with variant blocks from the hint VCF.
pub fn combine(
    locityper_variants: &[Variant],
    blocks: &VarBlocks,
    ref_region: &ReferenceRegion,
    ref_seq: &[u8],
    ploidy: usize,
) -> crate::Result<Vec<Variant>> {
    const ALIGNER_ACCURACY: u8 = 6;
    const ALIGNER_BAND: Option<i32> = Some(20);
    let aligner = Aligner::new(Default::default(), ALIGNER_ACCURACY, ALIGNER_BAND, false);

    let mut buffers = Buffers::new(ploidy);
    let n = locityper_variants.len();
    let ref_seq = RefSeq::new(ref_region.start(), ref_seq);
    let variants = &blocks.variants;
    let mut new_variants = Vec::new();
    let copied_up_to = 0;

    for &(start_ix, end_ix) in &blocks.blocks {
        assert!(start_ix < end_ix);
        let block_variants = &variants[start_ix..end_ix];
        let start = block_variants.first().unwrap().start;
        let end = block_variants.last().unwrap().end;
        let block_ps = (block_variants.len() > 1).then_some(start);
        let i = bisect::right_by(&locityper_variants, |var| var.end().cmp(&start));
        let j = bisect::position_of(&locityper_variants, |var| end <= var.start(), i, n);
        // new_records.extend_from_slice(&locityper_variants[copied_up_to..i]); [TODO] Copy variants from Locityper
        // [TODO] Update copied_up_to. (at least i).
        // [TODO] Add source.
        process_block(&locityper_variants[i..j], block_variants, ref_seq, &aligner, &mut new_variants, &mut buffers)?;
    }
    Ok(new_variants)
}
