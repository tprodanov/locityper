pub mod hint_vcf;

use std::{
    cell::OnceCell,
    fmt::{self, Display, Formatter},
    ffi::OsStr,
    path::Path,
};
use smallvec::{smallvec, SmallVec};
use htslib::{
    bcf::{
        self,
        record::{Record, Genotype, GenotypeAllele},
        header::Header,
    },
};
use crate::{
    seq::{
        self, subseq,
    },
    err::{add_path},
    ext,
};

/// Wrapper around a slice of the reference sequence.
#[derive(Clone, Copy)]
pub struct RefSeq<'a> {
    shift: u32,
    seq: &'a [u8],
}

impl<'a> RefSeq<'a> {
    #[inline]
    pub fn new(shift: u32, seq: &'a [u8]) -> Self {
        Self { shift, seq }
    }

    #[inline(always)]
    pub fn get(&self, start: u32, end: u32) -> &[u8] {
        subseq(&self.seq, start - self.shift, end - self.shift)
    }

    // /// Tries to get sequence. Returns None if out of bounds.
    // pub fn try_get(&self, start: u32, end: u32) -> Option<&[u8]> {
    //     let start = start.checked_sub(self.shift)? as usize;
    //     let end = (end - self.shift) as usize;
    //     (end <= self.seq.len()).then(|| &self.seq[start..end])
    // }

    #[inline]
    pub fn start(&self) -> u32 {
        self.shift
    }
}

#[inline]
fn has_unkown_allele(gt: &Genotype) -> bool {
    gt.iter().copied().any(|allele| matches!(allele, GenotypeAllele::UnphasedMissing | GenotypeAllele::PhasedMissing))
}

/// Obtains genotype quality from the record, if present, otherwise returns 0.
fn get_gq(record: &Record, sample_id: usize, gq_type: bcf::header::TagType) -> crate::Result<i32> {
    Ok(if gq_type == bcf::header::TagType::Integer {
        record.format(GQ_TAG).integer()?[sample_id].get(0).copied()
    } else {
        record.format(GQ_TAG).float()?[sample_id].get(0).map(|&x| x as i32)
    }.unwrap_or(0))
}

/// Returns the phase set of the sample, if present.
fn get_ps(record: &Record, sample_id: usize) -> Option<i32> {
    record.format(PS_TAG).integer().ok()?
        .get(sample_id)?
        .first()
        .copied()
        .filter(|x| *x >= i32::MIN + 1) // According to some sources, this can happen on missing entries (PS=.)
}

/// Growable vector with 2 elements on stack.
pub type SmallVec2<T> = SmallVec<[T; 2]>;

/// Growable vector with 2 elements on stack.
pub type SmallVec3<T> = SmallVec<[T; 2]>;

const GQ_TAG: &'static [u8; 2] = b"GQ";
const PS_TAG: &'static [u8; 2] = b"PS";

#[derive(Clone, Debug)]
pub struct Variant {
    start: u32,
    end: u32,
    /// Length of the longest allele.
    max_len: u32,
    alleles: SmallVec3<Vec<u8>>,
    /// Can actually represent genotype for multiple samples with fixed ploidy, one after another,
    /// the same way it is stored in htslib.
    genotype: Vec<GenotypeAllele>,
    genotype_qual: Option<i32>,
    phase_block: Option<i32>,
    homozygous: OnceCell<bool>,
    phased: bool,

    /// Any type of data that can be processed later during convertion into bcf::Record.
    custom_data: SmallVec<[u8; 16]>,
}

impl Variant {
    pub fn new(start: u32, end: u32, ref_allele: Vec<u8>) -> Self {
        Self {
            start, end,
            max_len: ref_allele.len() as u32,
            alleles: smallvec![ref_allele],
            genotype: Vec::new(),
            genotype_qual: None,
            phased: true,
            homozygous: OnceCell::new(),
            phase_block: None,
            custom_data: SmallVec::new(),
        }
    }

    /// Converts htslib variant into this structure.
    /// Expects certain ploidy and no unknown alleles.
    fn from_record(
        record: &Record,
        sample_id: usize,
        gq_type: bcf::header::TagType,
        has_ps: bool,
        ploidy: usize,
        unknown_allele: &mut u32,
        incorrect_ploidy: &mut u32,
        missing_seq: &mut u32,
        symbolic_alleles: &mut u32,
    ) -> crate::Result<Option<Self>> {
        let genotype = record.genotypes()?.get(sample_id);
        if has_unkown_allele(&genotype) {
            *unknown_allele += 1;
            return Ok(None)
        };
        if genotype.len() != ploidy {
            *incorrect_ploidy += 1;
            return Ok(None);
        }
        let start = record.pos() as u32;
        let end = record.end() as u32;
        let rec_alleles = record.alleles();
        let mut this = Variant::new(start, end, rec_alleles[0].to_vec());
        let allele_ix0 = genotype[0].index().unwrap();
        let mut homozygous = true;
        for &allele_ix in genotype.iter() {
            let phased = matches!(allele_ix, GenotypeAllele::Phased(_));
            let allele_ix = allele_ix.index().unwrap();
            homozygous &= allele_ix == allele_ix0;
            this.add_haplotype(rec_alleles[allele_ix as usize], phased);
        };
        if this.alleles.iter().any(|s| seq::has_n(s)) {
            *missing_seq += 1;
            return Ok(None);
        }
        if !this.standardize() {
            *symbolic_alleles += 1;
            return Ok(None);
        }
        this.genotype_qual = Some(get_gq(record, sample_id, gq_type)?);
        this.phase_block = if this.phased && !homozygous && has_ps { get_ps(record, sample_id) } else { None };
        this.homozygous = OnceCell::from(homozygous);
        Ok(Some(this))
    }

    fn standardize(&mut self) -> bool {
        self.alleles.iter_mut().map(|s| seq::standardize(s)).collect::<Result<(), _>>().is_ok()
    }

    #[inline]
    pub fn start(&self) -> u32 { self.start }

    #[inline]
    pub fn end(&self) -> u32 { self.end }

    #[inline]
    pub fn max_len(&self) -> u32 { self.max_len }

    #[inline]
    pub fn alleles(&self) -> &[Vec<u8>] {
        &self.alleles
    }

    /// Adds a new allele (if not seen already) and returns its index.
    pub fn only_add_allele(&mut self, allele: &[u8]) -> usize {
        self.alleles.iter().position(|old_allele| allele == old_allele)
            .unwrap_or_else(|| {
                self.max_len = self.max_len.max(allele.len() as u32);
                self.alleles.push(allele.to_vec());
                self.alleles.len() - 1
            })
    }

    /// Adds a new allele (if not seen already) and updates genotype.
    pub fn add_haplotype(&mut self, allele: &[u8], phased: bool) {
        let allele_ix = self.only_add_allele(allele) as i32;
        self.phased &= phased;
        self.genotype.push(
            if phased { GenotypeAllele::Phased(allele_ix) } else { GenotypeAllele::Unphased(allele_ix) });
    }

    #[inline]
    pub fn genotype_mut(&mut self) -> &mut Vec<GenotypeAllele> {
        self.homozygous.take(); // invalidate saved state.
        &mut self.genotype
    }

    // #[inline]
    // pub fn genotype(&self) -> &[GenotypeAllele] {
    //     &self.genotype
    // }

    /// Returns an iterator over unwrapped allele indices.
    #[inline]
    pub fn genotype_iter(&self) -> impl Iterator<Item = usize> + '_ {
        self.genotype.iter().map(|allele_ix| allele_ix.index().expect("Undefined allele") as usize)
    }

    /// Returns an iterator over allele sequences in the order specified by the genotype.
    #[inline]
    pub fn haplotypes(&self) -> impl Iterator<Item = &[u8]> {
        self.genotype_iter().map(|allele_ix| &self.alleles[allele_ix] as &[u8])
    }

    #[inline]
    pub fn set_genotype_qual(&mut self, gq: i32) {
        self.genotype_qual = Some(gq);
    }

    #[inline]
    pub fn genotype_qual(&self) -> i32 {
        self.genotype_qual.unwrap_or(0)
    }

    #[inline]
    pub fn set_phase_block(&mut self, phase_block: Option<i32>) {
        self.phase_block = phase_block;
    }

    #[inline]
    pub fn phase_block(&self) -> Option<i32> {
        self.phase_block
    }

    /// Creates record.
    /// WARN: Setting GQ and PS only works correctly if there is only processed sample.
    pub fn create_record(&self, writer: &bcf::Writer) -> crate::Result<Record> {
        let mut record = writer.empty_record();
        record.set_rid(Some(0));
        record.set_pos(i64::from(self.start));
        let alleles: Vec<_> = self.alleles.iter().map(|seq| seq as &[u8]).collect();
        record.set_alleles(&alleles)?;
        record.push_genotypes(&self.genotype)?;
        if let Some(gq) = self.genotype_qual {
            record.push_format_integer(GQ_TAG, &[gq])?;
        }
        if let Some(ps) = self.phase_block {
            record.push_format_integer(PS_TAG, &[ps])?;
        }
        Ok(record)
    }

    #[inline]
    pub fn phased(&self) -> bool {
        self.phased
    }

    pub fn apply_phasing(&mut self, new_to_old: &[usize]) {
        assert_eq!(self.genotype.len(), new_to_old.len());
        let new_genotype = new_to_old.iter()
            .map(|&i| GenotypeAllele::Phased(self.genotype[i].index().expect("Undefined allele") as i32))
            .collect();
        self.genotype = new_genotype;
        self.phased = true;
    }

    pub fn make_unphased(&mut self) {
        if self.phased {
            self.phased = false;
            self.genotype.iter_mut()
                .for_each(|a| *a = GenotypeAllele::Unphased(a.index().expect("Undefined allele") as i32));
        }
    }

    /// Returns true if this variant is homozygous.
    /// Calling genotype_mut resets the value.
    pub fn homozygous(&self) -> bool {
        *self.homozygous.get_or_init(|| {
            let Some(&allele0) = self.genotype.first() else { return true };
            self.genotype[1..].iter().all(|&allele| allele == allele0)
        })
    }

    /// Returns true if all alleles are reference.
    pub fn homozygous_reference(&self) -> bool {
        self.homozygous() && self.genotype.first().unwrap().index().unwrap() == 0
    }

    #[inline]
    pub fn custom_data(&self) -> &[u8] {
        &self.custom_data
    }

    #[inline]
    pub fn custom_data_mut(&mut self) -> &mut SmallVec<[u8; 16]> {
        &mut self.custom_data
    }

    /// Not accounting for phasing, these two variants are identical.
    /// Specifically, start and end positions are the same, as well as the multisets of alleles.
    pub fn matches_another(
        &self,
        other: &Variant,
        buffer: &mut Vec<u32>,
        cache: &mut Vec<Option<u32>>,
    ) -> bool {
        let ploidy = self.genotype.len();
        if self.start != other.start || self.end != other.end || ploidy != other.genotype.len() {
            return false
        };

        buffer.clear();
        buffer.extend(self.genotype.iter().map(|a| a.index().expect("Undefined allele")));

        cache.clear();
        cache.push(Some(0));
        cache.resize(ploidy, None);
        for allele in other.genotype.iter() {
            let i = allele.index().expect("Undefined allele") as usize;
            let allele_seq = &other.alleles[i];
            // [RUSTVER] Replace with Option::get_or_try_insert_with
            let j = *cache[i].get_or_insert_with(||
                self.alleles[1..].iter().position(|s| allele_seq == s).map(|j| j as u32 + 1).unwrap_or(u32::MAX));
            if j == u32::MAX { return false };
            buffer.push(j);
        }

        let (first, second) = buffer.split_at_mut(ploidy);
        first.sort_unstable();
        second.sort_unstable();
        first == second
    }
}

impl Display for Variant {
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        write!(f, "{}-{} ", self.start + 1, self.end)?;
        for (i, allele) in self.alleles.iter().enumerate() {
            if i > 0 {
                f.write_str(",")?;
            }
            f.write_str(std::str::from_utf8(allele).unwrap())?;
        }
        write!(f, " {:?} GQ {:?}", self.genotype, self.genotype_qual)
    }
}

/// Creates a VCF header with a single chromosome, optional length, and an iterator over sample names.
pub fn create_vcf_header<'a>(
    chrom: &str,
    length: Option<u32>,
    samples: impl Iterator<Item = &'a str>,
) -> Header {
    let mut header = Header::new();
    let contig_line = match length {
        Some(l) => format!("##contig=<ID={},length={}>", chrom, l),
        None => format!("##contig=<ID={}>", chrom),
    };
    header.push_record(contig_line.as_bytes());
    for sample in samples {
        header.push_sample(sample.as_bytes());
    }
    header.push_record(b"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">");
    header
}

/// Writes VCF file given a list of variants.
/// In comparison to `write_vcf`, this function allows to add additional changes to the record based on the
/// variant custom data.
pub fn write_vcf_with_custom_data(
    vcf_filename: impl AsRef<Path>,
    header: &bcf::header::Header,
    variants: &[Variant],
    process_custom_data: impl Fn(&mut Record, &[u8]) -> crate::Result<()>, // Second argument: variant.custom_data()
) -> crate::Result<()>
{
    let vcf_filename = vcf_filename.as_ref();
    let tmp_filename = ext::sys::temp_filename(vcf_filename);
    let bgzip = vcf_filename.extension().and_then(OsStr::to_str) == Some("gz");
    let mut writer = bcf::Writer::from_path(&tmp_filename, header, !bgzip, bcf::Format::Vcf)?;
    for var in variants {
        let mut record = var.create_record(&writer)?;
        process_custom_data(&mut record, var.custom_data())?;
        writer.write(&record)?;
    }
    std::mem::drop(writer);

    std::fs::rename(&tmp_filename, vcf_filename).map_err(add_path!(tmp_filename, vcf_filename))?;
    if bgzip {
        if let Err(e) = htslib::bcf::index::build(vcf_filename, None, 1, htslib::bcf::index::Type::Tbx) {
            log::error!("Could not construct tabix index for VCF file {}: {}", ext::fmt::path(vcf_filename), e);
        }
    }
    Ok(())
}

#[inline]
pub fn write_vcf(
    vcf_filename: impl AsRef<Path>,
    header: &bcf::header::Header,
    variants: &[Variant],
) -> crate::Result<()> {
    write_vcf_with_custom_data(vcf_filename, header, variants, |_, _| Ok(()))
}
