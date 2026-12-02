use std::{
    fs,
    str::FromStr,
    io::{self, BufRead},
    process::{Command, Stdio},
    cmp::{min, max, Ordering},
    path::{Path, PathBuf},
    time::Instant,
    sync::Arc,
};
use colored::Colorize;
use const_format::{str_repeat, concatcp};
use htslib::bam::{self, Read as BamRead};
use itertools::{izip, Itertools};
use crate::{
    err::{Error, error, validate_param, add_path},
    math::{
        Ln,
        distr::WithQuantile,
    },
    seq::{
        self, interv, recruit, minim_div,
        Interval,
        paf::{PafFile, PafParseResult},
        fastx::{self, FastxRead, SingleRecord},
        contigs::{ContigId, ContigNames, ContigSet, Genotype, DiscardedHaplotypes},
        cigar::Cigar,
        interv::ReferenceRegion,
        kmers::Kmer,
        counts::{KmerCount, KmerCounts},
        transfer::HapAlns,
    },
    var::{
        self, hint_vcf,
    },
    bg::{
        TECHNOLOGIES, BgDistr, Technology, SequencingInfo,
        err_prof::{EditThresh, EditDistCache},
    },
    ext::{
        self, TriangleMatrix,
        rand::XoshiroRng,
        fmt::{PrettyU32, PrettyU64, PrettyUsize, YesNo},
    },
    model::{
        self,
        Params as AssgnParams,
        locs::{self, AllAlignments},
        windows::{ContigInfos, WeightCalculator},
        distr_cache::DistrCache,
    },
    solvers::solve::{self, GenotypeInfo, Scheme},
    algo::{HashSet, HashMap},
};
use super::{
    paths, paf_vcf, DebugLvl,
    preproc::InputFiles,
};

pub const DEFAULT_CHUNK_LENGTH: u64 = 3_000_000;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum StopAfter {
    Recruit,
    Map,
    All,
}

impl FromStr for StopAfter {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match &s.to_lowercase() as &str {
            "recruit" | "recruitment" => Ok(Self::Recruit),
            "map" | "mapping" => Ok(Self::Map),
            "all" => Ok(Self::All),
            _ => Err(format!("Unknown --stop-after value {:?}", s)),
        }
    }
}

struct Args {
    in_files: InputFiles,
    preproc: Option<PathBuf>,
    databases: Vec<PathBuf>,
    output: Option<PathBuf>,
    basis: String,
    write_vcf: bool,

    subset_loci: HashSet<String>,
    ploidy: u8,
    priors: Option<PathBuf>,
    leave_out: HashSet<String>,
    reg_weights: Option<String>,

    threads: u16,
    rerun: super::Rerun,
    stop_after: StopAfter,
    strobealign: PathBuf,
    minimap: PathBuf,
    samtools: PathBuf,
    seed: Option<u64>,
    debug: DebugLvl,

    minimizer_kw: (u8, u8),
    match_frac: Option<f64>,
    match_len: u32,
    thresh_kmer_count: KmerCount,
    chunk_length: u64,
    recr_bed: String,
    alt_contig_len: u32,

    edit_thresh: Option<EditThresh>,
    assgn_params: AssgnParams,
    solvers: Vec<String>,
    use_paf: bool,

    transfer_div: f64,
    transfer_window: Option<u32>,
    transfer_step: Option<u32>,
    transfer_fails: u32,
    transfer_compl_kmer: u8,
    transfer_compl_frac: f64,

    hint_vcf: Option<PathBuf>,
    hint_params: hint_vcf::Params,
}

impl Default for Args {
    fn default() -> Self {
        Self {
            in_files: Default::default(),
            preproc: None,
            databases: Vec::new(),
            output: None,
            basis: "none".to_string(),
            write_vcf: false,

            subset_loci: HashSet::default(),
            ploidy: 2,
            priors: None,
            leave_out: HashSet::default(),
            reg_weights: None,

            threads: 8,
            rerun: super::Rerun::None,
            stop_after: StopAfter::All,
            strobealign: PathBuf::from("strobealign"),
            minimap: PathBuf::from("minimap2"),
            samtools: PathBuf::from("samtools"),
            seed: None,
            debug: DebugLvl::None,

            minimizer_kw: recruit::DEFAULT_MINIM_KW,
            match_frac: None,
            match_len: recruit::DEFAULT_MATCH_LEN,
            thresh_kmer_count: 50,
            chunk_length: DEFAULT_CHUNK_LENGTH,
            recr_bed: String::new(),
            alt_contig_len: 10_000_000,

            edit_thresh: None,
            assgn_params: Default::default(),
            solvers: Vec::new(),
            use_paf: true,

            transfer_div: 0.1,
            transfer_window: None,
            transfer_step: None,
            transfer_fails: 100,
            transfer_compl_kmer: 5,
            transfer_compl_frac: 0.66,

            hint_vcf: None,
            hint_params: Default::default(),
        }
    }
}

impl Args {
    /// Validate arguments, modifying some, if needed.
    fn validate(mut self) -> crate::Result<Self> {
        self.in_files.validate(false)?;
        self.threads = max(self.threads, 1);

        validate_param!(self.preproc.is_some(), "Preprocessing directory is not provided (see -p/--preproc)");
        validate_param!(!self.databases.is_empty(), "Database directory is not provided (see -d/--database)");
        validate_param!(self.output.is_some(), "Output directory is not provided (see -o/--output)");

        validate_param!(!self.recr_bed.starts_with("~~"),
            "--recr-bed ~~FILENAME was deprecated in favor of \
             --recr-bed @@FILENAME.bed (extension needs to be included as well)");
        if self.alt_contig_len > 0 && !self.recr_bed.is_empty() && !self.recr_bed.starts_with("@@") {
            log::debug!("Recruitment BED file (--recr-bed) provided \
                with non-zero alternative contig len (--recr-alt-len)");
        }

        validate_param!(self.ploidy > 0, "Ploidy must be positive");
        self.samtools = ext::sys::find_exe(self.samtools)?;
        self.assgn_params.validate()?;

        validate_param!(0 < self.transfer_compl_kmer && self.transfer_compl_kmer <= u16::MAX_KMER_SIZE,
            "k-mer size in --tr-compl must be between 1 and {}", u16::MAX_KMER_SIZE);
        self.write_vcf |= self.hint_vcf.is_some();
        Ok(self)
    }

    /// If transfer window / transfer step are None, sets them automatically.
    fn set_transfer_window(&mut self, mean_read_len: f64) -> crate::Result<()> {
        let window = self.transfer_window.get_or_insert_with(|| 1000.0_f64.max(mean_read_len * 3.0).ceil() as u32);
        let step = self.transfer_step.get_or_insert_with(|| window.div_ceil(3));
        validate_param!(step < window, "Transfer step ({}) must be smaller than the window size ({})",
            step, window);
        log::debug!("    During alignment recovery, use locally similar windows (sim >= {}) of size {} and step {}",
            crate::math::fmt_signif(self.transfer_div, 5), window, step);
        Ok(())
    }
}

fn fmt_def_match_frac() -> String {
    super::describe_defaults(
        TECHNOLOGIES.iter()
            .flat_map(|&tech| [(tech, false), (tech, true)].into_iter())
            .filter(|(tech, paired_end)| !paired_end || tech.paired_end_allowed()),
        |(tech, paired_end)|
            format!("{}{}", tech, if *paired_end { "-PE" } else if tech.paired_end_allowed() { "-SE" } else { "" }),
        |(tech, paired_end)| tech.default_match_frac(*paired_end)
    )
}

fn print_help(extended: bool) {
    const KEY: usize = 18;
    const VAL: usize = 5;
    const EMPTY: &'static str = str_repeat!(" ", KEY + VAL + 5);

    let defaults = Args::default();
    println!("{}", "Genotype complex loci.".yellow());

    println!("\n{}", "Usage:".bold());
    println!("    {} genotype (-i reads1.fq [reads2.fq] | -a reads.bam [--no-index] | -I in-list) \\", super::PROGRAM);
    println!("        -p preproc -d db -o out [args]");
    if !extended {
        println!("\nThis is a {} help message. Please use {} to see the full help.",
            "short".red(), "-H/--full-help".green());
    }

    println!("\n{}  (please see documentation for more information on {}/{}/{} arguments)",
        "Input/output arguments:".bold(), "-i".green(), "-a".green(), "-I".green());
    println!("    {:KEY$} {:VAL$}  Reads 1 and 2 in FASTA or FASTQ format, optionally gzip compressed.\n\
        {EMPTY}  Reads 1 are required, reads 2 are optional.",
        "-i, --input".green(), "FILE+".yellow());
    println!("    {} {}  Reads in BAM/CRAM format, mutually exclusive with {}.\n\
        {EMPTY}  Unless {}, mapped, sorted & indexed BAM/CRAM file is expected.\n\
        {EMPTY}  If provided, second file should contain path to the alignment index.",
        "-a, --alignment".green(), "FILE [FILE]".yellow(), "-i/--input".green(), "--no-index".green());
    println!("    {:KEY$} {:VAL$}  File with input filenames (see documentation).",
        "-I, --in-list".green(), "FILE".yellow());
    println!("    {:KEY$} {:VAL$}  Reference FASTA file. Required with input CRAM file ({} alns.cram).",
        "-r, --reference".green(), "FILE".yellow(), "-a".green());
    println!("    {:KEY$} {:VAL$}  Preprocessed dataset directory or `.gz` file (see {}).",
        "-p, --preproc".green(), "DIR".yellow(), concatcp!(super::PROGRAM, " preproc").underline());
    println!("    {:KEY$} {:VAL$}  Database directory (see {}).\n\
        {EMPTY}  Multiple databases allowed, but must contain unique loci names.",
        "-d, --database[s]".green(), "DIR+".yellow(), concatcp!(super::PROGRAM, " target").underline());
    println!("    {:KEY$} {:VAL$}  Haplotype basis to speed up read mapping (see {}):\n\
    {EMPTY}  - {} = <database>/loci/*/haplotypes-basis.fa.gz,\n\
    {EMPTY}  - {} = all haplotypes `.../haplotypes.fa.gz`  (default),\n\
        {EMPTY}  - otherwise, use custom `.../haplotypes-basis.{}.fa.gz`.",
        "-b, --basis".green(), "STR".yellow(), concatcp!(super::PROGRAM, " augment").underline(),
        "auto".yellow(), "none".yellow(), "STR".yellow());
    println!("    {:KEY$} {:VAL$}  Output directory.",
        "-o, --output".green(), "DIR".yellow());
    println!("    {:KEY$} {:VAL$}  Output BAM files for {} best genotypes [{}].",
        "-O, --out-bams".green(), "INT".yellow(), "INT".yellow(), super::fmt_def(defaults.assgn_params.out_bams));
    println!("    {:KEY$} {:VAL$}  Write approximate VCF files for each locus.",
        "    --write-vcf".green(), super::flag());

    println!("\n{}", "Optional arguments:".bold());
    println!("    {:KEY$} {:VAL$}  Interleaved paired-end reads in single input file.",
        "-^, --interleaved".green(), super::flag());
    println!("    {:KEY$} {:VAL$}  Use input BAM/CRAM file ({}) without index: goes over all reads.\n\
        {EMPTY}  Single-end and paired-end interleaved ({}) data is allowed.",
        "    --no-index".green(), super::flag(), "-a".green(), "-^".green());
    if extended {
        println!("    {:KEY$} {:VAL$}  Only analyze loci with names from this list.",
            "    --subset-loci".green(), "STR+".yellow());
        println!("    {:KEY$} {:VAL$}  Genotype priors. Contains three columns:\n\
            {EMPTY}  <locus>  <haplotypes through comma>  <log10 prior>.\n\
            {EMPTY}  Only specified genotypes are evaluated.",
            "    --priors".green(), "FILE".yellow());
        println!("    {:KEY$} {:VAL$}  Discard these samples/haplotypes from the reference panels.\n\
            {EMPTY}  Identical haplotypes with different names can still be used.",
            "--lo, --leave-out".green(), "STR+".yellow());

        println!("\n{}", "Alignment recovery:".bold());
        println!("    {:KEY$} {:VAL$}  Transfer alignments from haplotypes with pairwise divergence under\n\
            {EMPTY}  this value [{}]. Requires files <db>/loci/<locus>/{}*\n\
            {EMPTY}  (see {}). Use zero to disable alignment recovery.",
            "    --tr-div".green(), "NUM".yellow(), super::fmt_def_f64(defaults.transfer_div), paths::LOCUS_PAF_PREF,
            "locityper align".underline());
        println!("    {} {:VAL$} Use locally similar haplotypes with this window size [{}].\n\
            {EMPTY}  First argument: window size, second: step (= size / 3 if omitted).",
            "    --tr-window".green(), "INT [INT]".yellow(), super::fmt_def("auto"));
        println!("    {:KEY$} {:VAL$}  Skip to next alignment whenever alignment tranfer produces high edit\n\
            {EMPTY}  distance {} times [{}]. Use \"inf\" to continue indefinitely.",
            "    --tr-fails".green(), "INT".yellow(), "INT".yellow(), super::fmt_def(defaults.transfer_fails));
        println!("    {}   {}  During alignment transfer for short reads, use more accurate alignment\n\
            {EMPTY}  algorithm if fraction of unique {}-mers [{}] in 64 bp windows drops\n\
            {EMPTY}  below {} [{}]. Use 0 or 1 to always use cheap or expensive algorithms.",
            "    --tr-compl".green(), "INT NUM".yellow(),
            "INT".yellow(), super::fmt_def(defaults.transfer_compl_kmer),
            "NUM".yellow(), super::fmt_def(defaults.transfer_compl_frac));

        println!("\n{}", "Read recruitment:".bold());
        println!("    {}  {}  Use k-mers of size {} (<= {}) with smallest hash\n\
            {EMPTY}  across {} consecutive k-mers [{} {}].",
            "-m, --minimizer".green(), "INT INT".yellow(),
            "INT_1".yellow(), recruit::Minimizer::MAX_KMER_SIZE, "INT_2".yellow(),
            super::fmt_def(defaults.minimizer_kw.0), super::fmt_def(defaults.minimizer_kw.1));
        println!("    {:KEY$} {:VAL$}  Minimal fraction of minimizers that need to match reference.\n\
            {EMPTY}  Default: {}.",
            "-M, --match-frac".green(), "NUM".yellow(), fmt_def_match_frac());
        println!("    {:KEY$} {:VAL$}  Recruit long reads with a matching subregion of this length [{}].",
            "-L, --match-len".green(), "INT".yellow(),
            super::fmt_def(defaults.match_len));
        println!("    {:KEY$} {:VAL$}  Only use k-mers that appear less than {} times off target [{}].",
            "    --kmer-thresh".green(), "INT".yellow(), "INT".yellow(), super::fmt_def(defaults.thresh_kmer_count));
        println!("    {:KEY$} {:VAL$}  Recruit reads in chunks of this sum length [{}].\n\
            {EMPTY}  Impacts runtime in multi-threaded read recruitment.",
            "-c, --chunk-len".green(), "INT".yellow(),
            super::fmt_def(PrettyU64(defaults.chunk_length)));
        println!("    {:KEY$} {:VAL$}  Take user-defined BED file for recruitment from BAM/CRAM files.\n\
            {EMPTY}  Please use {} if you included alternative contigs.\n\
            {EMPTY}  Use {}{} to indicate relative path DB/{},\n\
            {EMPTY}  and {}{} to indicate relative paths DB/loci/*/{}.",
            "    --recr-bed".green(), "FILE".yellow(), "--recr-alt-len 0".green(),
            "@".yellow(), "FILE".yellow(), "FILE".yellow(),
            "@@".yellow(), "FILE".yellow(), "FILE".yellow());
        println!("    {:KEY$} {:VAL$}  Recruit reads from all contigs shorter than this length [{}].\n\
            {EMPTY}  Unmapped reads are always examined irrespective of this argument.",
            "    --recr-alt-len".green(), "INT".yellow(), super::fmt_def(PrettyU32(defaults.alt_contig_len)));

        println!("\n{}", "Filtering reads:".bold());
        println!("    {:KEY$} {:VAL$}\n\
            {EMPTY}  Discard reads that do not pass the first threshold, and read alignments\n\
            {EMPTY}  that do not pass the second threshold. Format: frac|pval thresh1 thresh2.\n\
            {EMPTY}  illumina: {} (compare edit dist. with fraction of read len.)\n\
            {EMPTY}  hifi/ont: {} (check edit distance p-value).",
            "    --edit-thresh".green(), "STR NUM NUM".yellow(),
            super::fmt_def(EditThresh::default_for(Technology::Illumina)),
            super::fmt_def(EditThresh::default_for(Technology::HiFi)));
        println!("    {} {}  In regions with complexity < {} [{}] allow short reads with\n\
            {EMPTY}  edit distance up to {} of read length [{}].",
            "    --poor-compl".green(), "NUM NUM".yellow(),
            "NUM_1".yellow(), super::fmt_def_f64(defaults.assgn_params.poor_compl),
            "NUM_2".yellow(), super::fmt_def_f64(defaults.assgn_params.poor_compl_edit));
        println!("    {} {}  Hard and soft thresholds for the number of region-specific\n\
            {EMPTY}  non-overlapping k-mers per read/read pair [{} {}].",
            "    --read-kmers".green(), "INT INT".yellow(),
            super::fmt_def(defaults.assgn_params.kmer_hard_thresh),
            super::fmt_def(defaults.assgn_params.kmer_soft_thresh));

        println!("\n{}", "Model parameters:".bold());
        println!("    {:KEY$} {:VAL$}  Solution ploidy [{}]. Ploidy over 2 currently not tested.",
            "-P, --ploidy".green(), "INT".yellow(), super::fmt_def(defaults.ploidy));
        println!("    {:KEY$} {:VAL$}  Log10 penalty for unmapped read alignments.\n\
            {EMPTY}  Default: {}.",
            "-U, --unmapped".green(), "NUM".yellow(),
            super::describe_defaults(TECHNOLOGIES.iter(), |t| t.to_string(), |&&t|
                crate::math::fmt_signif(Ln::to_log10(model::default_unmapped_penalty(t)).abs(), 3)));
        println!("    {:KEY$} {:VAL$}  Alignments to the same contig with likelihood difference larger\n\
            {EMPTY}  than {} (log10) are ignored. Default: <{}> + 1.",
            "-D, --prob-diff".green(), "NUM".yellow(), "NUM".yellow(), "-U".yellow());
        println!("    {:KEY$} {:VAL$}  Calculate linguistic complexity as a fraction\n\
            {EMPTY}  of non-repeated k-mers of this size [{}].",
            "    --complexity".green(), "INT".yellow(), super::fmt_def(defaults.assgn_params.complexity_k));
        println!("    {:KEY$} {}\n\
            {EMPTY}  Calculate weight based on the linguistic complexity [{} {}].\n\
            {EMPTY}  * {} = breakpoint (0, 1), weight at breakpoint will be 1/2.\n\
            {EMPTY}  * {} = power > 0. Regulates sigmoid slope (bigger = steeper).\n\
            {EMPTY}  Use {} to disable weights.",
            "    --compl-weight".green(), "NUM NUM | off".yellow(),
            super::fmt_def_f64(defaults.assgn_params.compl_weight_calc.as_ref().unwrap().breakpoint()),
            super::fmt_def_f64(defaults.assgn_params.compl_weight_calc.as_ref().unwrap().power()),
            "NUM_1".yellow(), "NUM_2".yellow(), "off".yellow());
        println!("    {:KEY$} {}\n\
            {EMPTY}  Calculate weight based on the fraction of region-specific k-mers [{} {}].\n\
            {EMPTY}  Same format as {}.",
            "    --kmers-weight".green(), "NUM NUM | off".yellow(),
            super::fmt_def_f64(defaults.assgn_params.kmers_weight_calc.as_ref().unwrap().breakpoint()),
            super::fmt_def_f64(defaults.assgn_params.kmers_weight_calc.as_ref().unwrap().power()),
            "--kmers-weight".green());
        println!("    {:KEY$} {:VAL$}  Specify explicit weights for haplotype subregions, e.g. based on\n\
            {EMPTY}  exons/introns. Can be either a two-column file (locus & path to BED),\n\
            {EMPTY}  or {} to indicate relative paths DB/loci/*/{}.\n\
            {EMPTY}  BED files must fully cover all haplotypes, 4th column = region weight.",
            "    --reg-weights".green(), "FILE".yellow(), "@@FILE".yellow(), "FILE".yellow());
        println!("    {:KEY$} {:VAL$}  Ignore windows with weight under this value [{}].",
            "    --min-weight".green(), "NUM".yellow(), super::fmt_def_f64(defaults.assgn_params.min_weight));
        println!("    {:KEY$} {:VAL$}  Likelihood skew (-1, 1) [{}]. Negative: alignment probabilities\n\
            {EMPTY}  matter more; Positive: read depth matters more.",
            "    --skew".green(), "NUM".yellow(), super::fmt_def_f64(defaults.assgn_params.lik_skew));
        println!("    {:KEY$} {:VAL$}  Compare read depth probability at copy number 1\n\
            {EMPTY}  against other copy numbers (possibly fractional) [{}].",
            "-A, --alt-cn".green(), "STR".yellow(), super::fmt_def(defaults.assgn_params.default_alt_cn));

        println!("\n{}", "Locus genotyping:".bold());
        println!("    {:KEY$} {:VAL$}  Solvers, can be specified multiple times (see documentation).\n\
            {EMPTY}  Default: {}.",
            "-S, --solver".green(), "STR".yellow(), super::fmt_def(solve::DEFAULT_STAGES));
        println!("    {:KEY$} {:VAL$}  Never skip intermediate solvers.",
            "    --dont-skip".green(), super::flag());
        println!("    {:KEY$} {:VAL$}  During pre-filtering, discard genotypes that have 10^{}\n\
            {EMPTY}  worse alignment probability than the best genotype [{}].",
            "    --filt-diff".green(), "NUM".yellow(), "NUM".yellow(),
            super::fmt_def_f64(Ln::to_log10(defaults.assgn_params.filt_diff)));
        println!("    {:KEY$} {:VAL$}  After each step, discard genotypes that have\n\
            {EMPTY}  smaller probability than 10^{} to be best [{}].",
            "    --prob-thresh".green(), "NUM".yellow(), "NUM".yellow(),
            super::fmt_def_f64(Ln::to_log10(defaults.assgn_params.prob_thresh)));
        println!("    {:KEY$} {:VAL$}  Randomly move read coordinates by at most {} bp [{}].",
            "-t, --tweak".green(), "INT".yellow(), "INT".yellow(), super::fmt_def("auto"));
        println!("    {:KEY$} {:VAL$}  Use pairwise haplotype alignments (db/loci/*/haplotypes.paf.gz)\n\
            {EMPTY}  to identify potentially incorrect predictions [{}].",
            "    --use-paf".green(), "y|n".yellow(), super::fmt_def(YesNo::from(defaults.use_paf)));

        println!("\n{}", "Hint VCF file:".bold());
        println!("    {:KEY$} {:VAL$}  Incorporate information from this VCF file.",
            "    --hint-vcf".green(), "FILE".yellow());
        println!("    {:KEY$} {:VAL$}  Only examine variants with this genotype quality [{}].",
            "    --hint-gq".green(), "INT".yellow(), super::fmt_def(defaults.hint_params.min_gq));
        println!("    {:KEY$} {:VAL$}  Incorporate variants up to this length [{}].",
            "    --hint-len".green(), "INT".yellow(), super::fmt_def(defaults.hint_params.incorporate_len));
        println!("    {:KEY$} {:VAL$}  VCF sample name.",
            "    --hint-sample".green(), "STR".yellow());
    }

    println!("\n{}", "Execution arguments:".bold());
    println!("    {:KEY$} {:VAL$}  Number of threads [{}].",
        "-@, --threads".green(), "INT".yellow(), super::fmt_def(defaults.threads));
    println!("    {:KEY$} {:VAL$}  Rerun everything ({}); do not rerun read recruitment ({});\n\
        {EMPTY}  or do not rerun completed loci ({}, default).",
        "    --rerun".green(), "STR".yellow(), "all".yellow(), "part".yellow(), "none".yellow());
    println!("    {:KEY$} {:VAL$}  Stop after one of the steps: {}, {} or {} (default).",
        "    --stop-after".green(), "STR".yellow(),
        "recruit".yellow(), "map".yellow(), "all".yellow());
    println!("    {:KEY$} {:VAL$}  Random seed. Ensures reproducibility for the same\n\
        {EMPTY}  input and program version.",
        "-s, --seed".green(), "INT".yellow());
    println!("    {:KEY$} {:VAL$}  Save debug CSV files: 0 = none, 1 = some, 2 = all.",
        "    --debug".green(), "INT".yellow());
    if extended {
        println!("    {:KEY$} {:VAL$}  Strobealign executable [{}].",
            "    --strobealign".green(), "EXE".yellow(), super::fmt_def(defaults.strobealign.display()));
        println!("    {:KEY$} {:VAL$}  Minimap2 executable    [{}].",
            "    --minimap".green(), "EXE".yellow(), super::fmt_def(defaults.minimap.display()));
        println!("    {:KEY$} {:VAL$}  Samtools executable    [{}].",
            "    --samtools".green(), "EXE".yellow(), super::fmt_def(defaults.samtools.display()));
    }

    println!("\n{}", "Other arguments:".bold());
    println!("    {:KEY$} {:VAL$}  Show this help message.", "-h, --help".green(), "");
    println!("    {:KEY$} {:VAL$}  Show {} help message.", "-H, --full-help".green(), "", "extended".red());
    println!("    {:KEY$} {:VAL$}  Show version.", "-V, --version".green(), "");
}

fn parse_args(argv: &[String]) -> crate::Result<Args> {
    if argv.is_empty() {
        print_help(false);
        std::process::exit(1);
    }
    use lexopt::prelude::*;
    let mut args = Args::default();
    let mut parser = lexopt::Parser::from_args(argv);

    while let Some(arg) = parser.next()? {
        match arg {
            Short('i') | Long("input") => {
                let mut values = parser.values()?.take(2);
                args.in_files.reads1.push(values.next().expect("First argument is always present").parse()?);
                if let Some(val) = values.next() {
                    args.in_files.reads2.push(val.parse()?);
                }
            }
            Short('a') | Long("aln") | Long("alns") | Long("alignment") | Long("alignments") => {
                let mut values = parser.values()?.take(2);
                let aln_filename = values.next().expect("First argument is always present").parse()?;
                let idx_filename = values.next().as_ref().map(ValueExt::parse).transpose()?;
                args.in_files.alns.push((aln_filename, idx_filename));
            }
            Short('I') | Long("in-list") | Long("input-list") => args.in_files.in_list = Some(parser.value()?.parse()?),
            Short('r') | Long("reference") => args.in_files.reference = Some(parser.value()?.parse()?),
            Short('p') | Long("preproc") | Long("preprocessing") => args.preproc = Some(parser.value()?.parse()?),
            Short('d') | Long("db") | Long("database") | Long("databases") => {
                for val in parser.values()? {
                    args.databases.push(val.parse()?);
                }
            }
            Short('b') | Long("basis") => args.basis = parser.value()?.parse()?,
            Short('o') | Long("output") => args.output = Some(parser.value()?.parse()?),
            Long("subset-loci") | Long("loci-subset") => {
                for val in parser.values()? {
                    args.subset_loci.insert(val.parse()?);
                }
            }
            Long("priors") => args.priors = Some(parser.value()?.parse()?),
            Long("leave-out") | Long("lo") => {
                for val in parser.values()? {
                    args.leave_out.insert(val.parse()?);
                }
            }
            Long("reg-weights") | Long("region-weights") => args.reg_weights = Some(parser.value()?.parse()?),
            Long("write-vcf") => args.write_vcf = true,

            Short('m') | Long("minimizer") | Long("minimizers") =>
                args.minimizer_kw = (parser.value()?.parse()?, parser.value()?.parse()?),
            Short('M') | Long("match-frac") | Long("match-fraction") =>
                args.match_frac = Some(parser.value()?.parse()?),
            Short('L') | Long("match-len") | Long("match-length") =>
                args.match_len = parser.value()?.parse::<PrettyU32>()?.get(),
            Long("kmer-thresh") => args.thresh_kmer_count = parser.value()?.parse()?,
            Short('c') | Long("chunk") | Long("chunk-len") =>
                args.chunk_length = parser.value()?.parse::<PrettyU64>()?.get(),
            Long("recr-bed") => args.recr_bed = parser.value()?.parse()?,
            Long("recr-alt-len") => args.alt_contig_len = parser.value()?.parse::<PrettyU32>()?.get(),

            Short('P') | Long("ploidy") => args.ploidy = parser.value()?.parse()?,
            Long("skew") => args.assgn_params.lik_skew = parser.value()?.parse()?,
            Short('A') | Long("alt-cn") => {
                let alt_cn_str: String = parser.value()?.parse()?;
                args.assgn_params.alt_cn.clear();
                for val in alt_cn_str.split(',') {
                    args.assgn_params.alt_cn.push(val.parse()
                        .map_err(|_| error!(InvalidInput, "Cannot parse -A/--alt-cn {}", alt_cn_str))?);
                }
            }
            Short('U') | Long("unmapped") =>
                args.assgn_params.unmapped_penalty = -Ln::from_log10(parser.value()?.parse::<f64>()?).abs(),
            Short('D') | Long("prob-diff") => args.assgn_params.prob_diff = Ln::from_log10(parser.value()?.parse()?),
            Long("complexity") => args.assgn_params.complexity_k = parser.value()?.parse()?,
            Long("kmers-weight") => {
                let first = parser.value()?;
                if first == "off" {
                    args.assgn_params.kmers_weight_calc = None;
                } else {
                    args.assgn_params.kmers_weight_calc = Some(
                        WeightCalculator::new(first.parse()?, parser.value()?.parse()?)?);
                }
            }
            Long("compl-weight") => {
                let first = parser.value()?;
                if first == "off" {
                    args.assgn_params.compl_weight_calc = None;
                } else {
                    args.assgn_params.compl_weight_calc = Some(
                        WeightCalculator::new(first.parse()?, parser.value()?.parse()?)?);
                }
            }
            Long("poor-compl") | Long("poor-complexity") => {
                args.assgn_params.poor_compl = parser.value()?.parse()?;
                args.assgn_params.poor_compl_edit = parser.value()?.parse()?;
            }
            Long("min-weight") => args.assgn_params.min_weight = parser.value()?.parse()?,
            Long("read-kmers") => {
                args.assgn_params.kmer_hard_thresh = parser.value()?.parse()?;
                args.assgn_params.kmer_soft_thresh = parser.value()?.parse()?;
            }
            Long("edit-thresh") => args.edit_thresh = Some(EditThresh::parse(
                &parser.value()?.parse::<String>()?, parser.value()?.parse()?, parser.value()?.parse()?)?),

            Short('S') | Long("solver") => args.solvers.push(parser.value()?.parse()?),
            Long("dont-skip") => args.assgn_params.dont_skip = true,
            Long("filt-diff") | Long("filt-difference") | Long("filter-diff") =>
                args.assgn_params.filt_diff = Ln::from_log10(parser.value()?.parse()?),
            Long("prob-thresh") | Long("prob-threshold") =>
                args.assgn_params.prob_thresh = Ln::from_log10(parser.value()?.parse()?),
            Short('t') | Long("tweak") => {
                let val = parser.value()?;
                args.assgn_params.tweak = if val == "auto" {
                    None
                } else {
                    Some(val.parse()?)
                };
            }
            Short('O') | Long("out-bams") => args.assgn_params.out_bams = parser.value()?.parse::<PrettyUsize>()?.get(),

            Short('^') | Long("interleaved") => args.in_files.interleaved = true,
            Long("no-index") => args.in_files.no_index = true,
            Short('@') | Long("threads") => args.threads = parser.value()?.parse()?,
            Long("rerun") => args.rerun = parser.value()?.parse()?,
            Long("stop-after") => args.stop_after = parser.value()?.parse()?,
            Short('s') | Long("seed") => args.seed = Some(parser.value()?.parse()?),
            Long("debug") => args.debug = DebugLvl::from(parser.value()?.parse::<u8>()?),
            Long("strobealign") => args.strobealign = parser.value()?.parse()?,
            Long("minimap") | Long("minimap2") => args.minimap = parser.value()?.parse()?,
            Long("samtools") => args.samtools = parser.value()?.parse()?,
            Long("use-paf") => args.use_paf = parser.value()?.parse::<YesNo>()?.into(),

            Long("tr-div") => args.transfer_div = parser.value()?.parse()?,
            Long("tr-window") => {
                let mut values = parser.values()?.take(2);
                let arg1: String = values.next().expect("First argument is always present").parse()?;
                if arg1 == "auto" {
                    args.transfer_window = None;
                } else {
                    args.transfer_window = Some(arg1.parse::<PrettyU32>()
                        .map_err(|e| lexopt::Error::ParsingFailed {
                            value: "--tr-window".to_string(), error: Box::new(e) })?
                        .get());
                    args.transfer_step = values.next()
                        .map(|val| val.parse::<PrettyU32>())
                        .transpose()?
                        .map(PrettyU32::get);
                }
            }
            Long("tr-fails") => args.transfer_fails = parser.value()?.parse::<PrettyU32>()?.get(),
            Long("tr-compl") => {
                args.transfer_compl_kmer = parser.value()?.parse()?;
                args.transfer_compl_frac = parser.value()?.parse()?;
            }

            Long("hint-vcf") => args.hint_vcf = Some(parser.value()?.parse()?),
            Long("hint-gq") => args.hint_params.min_gq = parser.value()?.parse()?,
            Long("hint-len") => args.hint_params.incorporate_len = parser.value()?.parse()?,
            Long("hint-sample") => args.hint_params.sample = Some(parser.value()?.parse()?),

            Short('V') | Long("version") => {
                super::print_version();
                std::process::exit(0);
            }
            Short('h') | Long("help") => {
                print_help(false);
                std::process::exit(0);
            }
            Short('H') | Long("full-help") | Long("hidden-help") => {
                print_help(true);
                std::process::exit(0);
            }
            _ => Err(arg.unexpected())?,
        }
    }
    Ok(args)
}

/// Loads priors from a file with three columns: <locus> <genotype> <log10-prior>.
/// Repeated lines <locus> <genotype> are not allowed.
///
/// Output dictionary: `locus -> { genotype -> ln-prior }`.
fn load_priors(path: &Path) -> crate::Result<HashMap<String, HashMap<String, f64>>> {
    let mut res: HashMap<String, HashMap<String, f64>> = HashMap::default();
    for line in ext::sys::open(path)?.lines() {
        let line = line.map_err(add_path!(path))?;
        if line.starts_with('#') {
            continue;
        }
        let cols: Vec<_> = line.trim_end().split_whitespace().collect();
        if cols.len() < 3 {
            return Err(error!(InvalidData,
                "Cannot parse genotype priors: invalid line {:?} (expected at least 3 columns)", line));
        }
        let locus = cols[0];
        let gt = cols[1];
        let prior: f64 = cols[2].parse()
            .map(Ln::from_log10)
            .map_err(|_| error!(InvalidData, "Cannot parse genotype priors: offending line {:?}", line))?;
        if prior > 0.0 {
            return Err(error!(InvalidData,
                "Cannot parse genotype priors: offending line {:?} (priors must be in log-10 space)", line));
        }

        if let Some(old_prior) = res.entry(locus.to_owned()).or_default().insert(gt.to_owned(), prior)
            && old_prior != prior
        {
            return Err(error!(InvalidData,
                "Cannot parse genotype priors: locus {} genotype {} contains two priors ({} and {})",
                locus, gt, Ln::from_log10(old_prior), Ln::from_log10(prior)));
        }
    }
    Ok(res)
}

/// Parses `--reg-weights` and returns a vector of paths to BED files with subregion weights for each locus
/// (None if file does not exist, or not specified).
///
/// Argument can be either
/// * filename: two-column text file, where first column = locus, second column = filename.
/// ** @@filename: look up each BED file in <db>/loci/<locus>/filename.
pub fn load_explicit_weights(cli_arg: &str, loci: &[LocusData]) -> crate::Result<Vec<Option<PathBuf>>> {
    log::debug!("Extracting BED paths from --reg-weights {}", ext::fmt::path(cli_arg));
    let mut paths = vec![None; loci.len()];
    if cli_arg.starts_with('@') {
        let basename = cli_arg.trim_start_matches('@');
        for (locus, mut_path) in itertools::izip!(loci, &mut paths) {
            let filename = locus.out_dir.join(&basename);
            if filename.exists() {
                *mut_path = Some(filename);
            }
        }
    } else {
        let reg_filename = Path::new(cli_arg);
        let locus_ix: HashMap<String, usize> = loci.iter().enumerate()
            .map(|(i, locus)| (locus.contig_set().tag().to_string(), i)).collect();
        let dirname = ext::sys::parent_unless_tty(reg_filename);
        for line in ext::sys::open(reg_filename)?.lines() {
            let line = line.map_err(add_path!(reg_filename))?;
            if line.starts_with('#') {
                continue;
            }
            let split: smallvec::SmallVec<[&str; 2]> = line.split_whitespace().collect();
            if split.len() != 2 {
                return Err(error!(ParsingError, "Failed to parse {}: more than 2 entries on line `{}`",
                    ext::fmt::path(reg_filename), line));
            }
            let locus = split[0];
            let Some(ix) = locus_ix.get(locus) else {
                log::debug!("    Ignoring line `{}` in {} (not in the database/already completed)",
                    line, ext::fmt::path(reg_filename));
                continue
            };
            let filename = ext::sys::add_dir(dirname, split[1]);
            if !filename.exists() {
                return Err(error!(ParsingError, "Failed to parse {}: file {} does not exist",
                    ext::fmt::path(reg_filename), ext::fmt::path(filename)));
            }
            paths[*ix] = Some(filename);
        }
    }
    let missing: Vec<_> = paths.iter().positions(Option::is_none).collect();
    if !missing.is_empty() {
        log::debug!("Found region weight files for {} loci, missing files for {} loci (e.g. {})",
            loci.len() - missing.len(), missing.len(), loci[missing[0]].contig_set().tag())
    }
    Ok(paths)
}

pub(super) struct LocusData {
    set: Arc<ContigSet>,
    disc_haps: DiscardedHaplotypes,
    kmer_counts: KmerCounts,
    /// Input directory DB/loci/LOCUS
    db_dir: PathBuf,
    /// Output directory OUT/loci/LOCUS.
    out_dir: PathBuf,
    /// How many contigs were there before subsetting.
    init_nhaps: usize,
    /// In case of leave-out haplotypes, keep these indices.
    keep_ixs: Option<Vec<usize>>,
}

impl LocusData {
    pub fn new(
        set: ContigSet,
        disc_haps: DiscardedHaplotypes,
        kmer_counts: KmerCounts,
        db_locus_dir: &Path,
        out_locus_dir: &Path,
    ) -> Self {
        Self {
            db_dir: db_locus_dir.to_owned(),
            out_dir: out_locus_dir.to_owned(),
            init_nhaps: set.len(),
            set: Arc::new(set),
            disc_haps, kmer_counts,
            keep_ixs: None,
        }
    }

    #[inline(always)]
    pub fn contig_set(&self) -> &Arc<ContigSet> {
        &self.set
    }

    #[inline(always)]
    pub fn db_dir(&self) -> &Path {
        &self.db_dir
    }

    #[inline(always)]
    pub fn out_dir(&self) -> &Path {
        &self.out_dir
    }
}

struct Filenames {
    /// Temporary file with recruited reads.
    tmp_reads_filename: PathBuf,
    /// Final file with recruited reads.
    reads_filename: PathBuf,
    /// Temporary file with read alignments to the haplotypes.
    tmp_aln_filename: PathBuf,
    /// Final file with read alignments to the haplotypes.
    aln_filename: PathBuf,
}

impl Filenames {
    fn new(out_dir: &Path) -> Self {
        Self {
            tmp_reads_filename: out_dir.join("reads.tmp.fq"),
            reads_filename: out_dir.join("reads.fq"),
            tmp_aln_filename: out_dir.join("aln.tmp.bam"),
            aln_filename: out_dir.join("aln.bam"),
        }
    }
}

/// Removes all files with `.gz` extension, as well as `alns` directory, if it exists.
fn clean_dir(dir: &Path, n_warnings: &mut usize) -> crate::Result<()> {
    let gz_files = ext::sys::filenames_with_ext(dir, "gz")?;
    let alns_dir = dir.join(paths::ALNS_DIR);
    let alns_exist = alns_dir.exists();
    if !gz_files.is_empty() || alns_exist {
        match (*n_warnings).cmp(&3) {
            Ordering::Less  => log::warn!("    Partially cleaning {}", ext::fmt::path(dir)),
            Ordering::Equal => log::warn!("    More directories cleaned, warnings suppressed"),
            Ordering::Greater => {}
        }
        *n_warnings += 1;
    }
    for filename in gz_files.into_iter() {
        if let Err(e) = fs::remove_file(&filename) {
            log::error!("Cannot remove {}: {}", filename.display(), e);
        }
    }
    if alns_exist {
        if let Err(e) = fs::remove_dir_all(&alns_dir) {
            log::error!("Cannot remove directory {}: {}", alns_dir.display(), e);
        }
    }
    Ok(())
}

/// Loads all loci from the database. If `subset_loci` is not empty, only loads loci that are contained in it.
/// Depending on the `rerun` argument, cleans output directory.
/// `out_path` corresponds to base output directory, actual output directories will be `OUT_PATH/loci/LOCUS`.
pub(super) fn load_loci(
    databases: &[impl AsRef<Path>],
    out_path: &Path,
    subset_loci: &HashSet<String>,
    rerun: super::Rerun,
    leave_out: &HashSet<String>,
) -> crate::Result<Vec<LocusData>>
{
    log::info!("Loading database");
    let out_loci_dir = out_path.join(paths::LOCI_DIR);
    let mut loci = Vec::new();
    let mut total_entries = 0;
    let mut n_warnings = 0;
    let mut loci_names = HashSet::default();

    for db_path in databases {
        let loci_subdirs = super::add::load_loci_subdirs(db_path.as_ref())?;
        total_entries += loci_subdirs.len();
        for (name, db_locus_dir) in loci_subdirs {
            if !subset_loci.is_empty() && !subset_loci.contains(&name) {
                log::trace!("Skipping locus {} (not in the subset loci)", name);
                continue;
            }
            if !loci_names.insert(name.to_owned()) {
                log::error!("Duplicate locus {} in the database, ignoring the second instance", name);
                continue;
            }
            let out_locus_dir = out_loci_dir.join(&name);
            if !rerun.prepare_and_clean_dir(&out_locus_dir, |path| clean_dir(path, &mut n_warnings))? {
                continue;
            }

            let fasta_fname = db_locus_dir.join(paths::LOCUS_FASTA);
            let kmers_fnames = [db_locus_dir.join(paths::KMERS_BR), db_locus_dir.join(paths::KMERS_LZ4)];
            let (set, kmer_counts) = match ContigSet::load_with_kmer_counts(&name, &fasta_fname, &kmers_fnames) {
                Ok(res) => res,
                Err(e) => {
                    log::error!("Could not load locus information from {}: {}",
                    ext::fmt::path(&db_locus_dir), e.display());
                    continue;
                }
            };
            let disc_haps = DiscardedHaplotypes::load_if_present(
                db_locus_dir.join(paths::DISCARDED_HAPS), set.contigs())?;
            let mut locus_data = LocusData::new(set, disc_haps, kmer_counts, &db_locus_dir, &out_locus_dir);
            if !leave_out.is_empty() {
                let (ixs, new_set) = locus_data.set.extract_subset(leave_out, &locus_data.disc_haps)?;
                locus_data.set = Arc::new(new_set);
                if ixs.len() != locus_data.init_nhaps {
                    locus_data.kmer_counts = locus_data.kmer_counts.thin_out(ixs.iter().copied());
                }
                locus_data.keep_ixs = Some(ixs);
            }
            loci.push(locus_data);
        }
    }
    let n = loci.len();
    if n == 0 {
        log::warn!("Zero loci to analyze");
    } else if n < total_entries {
        log::info!("Loaded {} loci, skipped {} directories", n, total_entries - n);
    } else {
        log::info!("Loaded {} loci", n);
    }
    Ok(loci)
}

/// Add padding to regions, add full short contigs and merge everything within `merge_distance`.
pub(super) fn postprocess_targets(
    mut intervals: Vec<Interval>,
    contigs: &Arc<ContigNames>,
    padding: u32,
    alt_contig_len: u32,
    merge_distance: u32,
) -> Vec<Interval>
{
    for interv in intervals.iter_mut() {
        *interv = interv.add_padding(padding);
    }
    for (id, &len) in contigs.ids().zip(contigs.lengths()) {
        if len < alt_contig_len {
            intervals.push(Interval::full_contig(Arc::clone(&contigs), id));
        }
    }
    intervals.sort();
    let merged = Interval::merge(&intervals, merge_distance);
    log::info!("Fetch reads from {} regions (sum length {:.1} Mb) + unmapped reads", merged.len(),
        1e-6 * f64::from(merged.iter().map(Interval::len).sum::<u32>()));
    merged
}

fn load_recr_targets<'a>(
    contigs: &Arc<ContigNames>,
    filt_loci: impl Iterator<Item = &'a LocusData>,
    bed_basename: &str,
    intervals: &mut Vec<Interval>,
) -> crate::Result<()>
{
    for locus in filt_loci {
        let bed_filename = locus.db_dir.join(&bed_basename);
        for line in ext::sys::open(&bed_filename)?.lines() {
            let line = line.map_err(add_path!(bed_filename))?;
            match Interval::parse_bed_from_split(&mut line.split('\t'), &contigs) {
                Ok(interv) => intervals.push(interv),
                Err(Error::ParsingError(e)) => log::error!(
                    "[{}] Cannot parse locus coordinates ({}), the region may be absent from the BAM/CRAM file",
                    locus.set.tag(), e),
                Err(e) => log::error!("[{}] Cannot parse locus coordinates ({})", locus.set.tag(), e.display()),
            }
        }
    }
    Ok(())
}

/// Prepare fetch regions for a list of regions.
/// Additionally, add all short contigs.
fn create_fetch_targets<'a>(
    databases: &[PathBuf],
    contigs: &Arc<ContigNames>,
    bg_distr: &BgDistr,
    filt_loci: impl Iterator<Item = &'a LocusData>,
    recr_bed: &str,
    alt_contig_len: u32,
) -> crate::Result<Vec<Interval>>
{
    const MERGE_DISTANCE: u32 = 1000;
    let mut intervals = Vec::new();

    if recr_bed.is_empty() {
        load_recr_targets(contigs, filt_loci, paths::LOCUS_BED, &mut intervals)?;
    } else if let Some(fname) = recr_bed.strip_prefix("@@") {
        load_recr_targets(contigs, filt_loci, fname, &mut intervals)?;
    } else if let Some(fname) = recr_bed.strip_prefix("@") {
        for db_dir in databases {
            interv::load_bed(&db_dir.join(fname), contigs, &mut intervals)?;
        }
    } else {
        interv::load_bed(&Path::new(recr_bed), contigs, &mut intervals)?;
    }

    let padding = if let Some(distr) = bg_distr.insert_distr().distr() {
        distr.quantile(0.999).ceil().min(10_000.0) as u32 + 100
    } else {
        1000
    };
    Ok(postprocess_targets(intervals, contigs, padding, alt_contig_len, MERGE_DISTANCE))
}

/// Check first read in the BAM/CRAM file, and check if it is paired.
fn identify_pairedness(bam_reader: &mut bam::IndexedReader) -> crate::Result<bool> {
    bam_reader.fetch(bam::FetchDefinition::All)?;
    let mut record = bam::Record::new();
    if bam_reader.read(&mut record).transpose()?.is_none() {
        Err(error!(InvalidData, "Input BAM/CRAM file is empty"))
    } else {
        log::debug!("Input BAM/CRAM file is identified as {}-end",
            if record.is_paired() { "paired" } else { "single"});
        Ok(record.is_paired())
    }
}

/// Recruit reads to targets, depending on the reader type.
///
/// is_paired_end - needed for BAM/CRAM files. If unknown, `identify_pairedness` is called.
pub(super) fn recruit_to_targets(
    targets: &recruit::Targets,
    in_files: &InputFiles,
    writers: impl recruit::Writers,
    is_paired_end: Option<bool>,
    threads: u16,
    chunk_size: usize,
    subsampling: Option<(f64, XoshiroRng)>,
    get_targets: impl FnOnce(&Arc<ContigNames>) -> crate::Result<Vec<Interval>>,
) -> crate::Result<recruit::Progress>
{
    if in_files.has_indexed_alignment() {
        assert!(in_files.alns.len() == 1);
        let (bam_filename, idx_option) = &in_files.alns[0];
        let mut bam_reader = if let Some(idx_filename) = idx_option {
            bam::IndexedReader::from_path_and_index(bam_filename, idx_filename)?
        } else {
            bam::IndexedReader::from_path(bam_filename)?
        };
        fastx::set_reference(bam_filename, &mut bam_reader, &in_files.reference, None)?;
        let contigs = Arc::new(ContigNames::from_bam_header("bam", bam_reader.header())?);
        let fetch_regions = get_targets(&contigs)?;
        let is_paired_end = is_paired_end.map(Ok).unwrap_or_else(|| identify_pairedness(&mut bam_reader))?;

        let reader = fastx::IndexedBamReader::new(bam_filename.to_path_buf(), bam_reader, fetch_regions)?;
        // Need a lot of if-elses to have compile-time optimizations based on input data and the number of targets :]
        if is_paired_end {
            targets.recruit(fastx::PairedBamReader::new(reader), writers, threads, chunk_size, subsampling)
        } else {
            targets.recruit(reader, writers, threads, chunk_size, subsampling)
        }
    } else {
        fastx::process_readers!(in_files, None; let {} reader;
            { targets.recruit(reader, writers, threads, chunk_size, subsampling) })
    }
}

/// Calculate chunk size based on the chunk length (sum bp, processed in one chunk) and mean read length.
pub fn calculate_chunk_size(chunk_length: u64, mean_read_len: f64, is_paired_end: bool) -> usize {
    max(1, (chunk_length as f64 / mean_read_len * (if is_paired_end { 0.5 } else { 1.0 })) as usize)
}

/// Recruits reads to all loci, where neither reads nor alignments are available.
fn recruit_reads(
    loci: &[(LocusData, Filenames)],
    bg_distr: &BgDistr,
    args: &Args,
    recr_params: recruit::Params,
) -> crate::Result<()>
{
    let filt_loci: Vec<_> = loci.iter()
        .filter(|(_, filenames)| !filenames.reads_filename.exists() && !filenames.aln_filename.exists())
        .collect();
    if filt_loci.is_empty() {
        log::info!("Skipping read recruitment");
        return Ok(());
    }
    let n_filt_loci = filt_loci.len();
    if n_filt_loci < loci.len() {
        log::info!("Skipping read recruitment to {} loci", loci.len() - n_filt_loci);
    }

    log::info!("Generating recruitment targets");
    let mut target_builder = recruit::TargetBuilder::new(recr_params);
    let mut writers = Vec::with_capacity(n_filt_loci);
    let mean_read_len = bg_distr.seq_info().mean_read_len();

    for (locus, filenames) in filt_loci.iter() {
        target_builder.add(&locus.set, &locus.kmer_counts, mean_read_len);
        // Output files with a large buffer (4 Mb).
        const BUFFER: usize = 4_194_304;
        writers.push(fs::File::create(&filenames.tmp_reads_filename)
            .map_err(add_path!(&filenames.tmp_reads_filename))
            .map(|w| io::BufWriter::with_capacity(BUFFER, w))?);
    }
    let targets = target_builder.finalize();
    let is_paired_end = bg_distr.insert_distr().is_paired_end();
    let chunk_size = calculate_chunk_size(args.chunk_length, mean_read_len, is_paired_end);
    recruit_to_targets(&targets, &args.in_files, writers, Some(is_paired_end), args.threads, chunk_size, None,
        |contigs| create_fetch_targets(&args.databases, contigs, bg_distr, filt_loci.iter().map(|t| &t.0),
            &args.recr_bed, args.alt_contig_len))?;

    for (_, filenames) in filt_loci.iter() {
        fs::rename(&filenames.tmp_reads_filename, &filenames.reads_filename)
            .map_err(add_path!(filenames.tmp_reads_filename, &filenames.reads_filename))?;
    }
    Ok(())
}

/// Map reads with either Strobealign or Minimap2.
fn create_mapping_command(
    ref_path: &Path,
    reads_path: &Path,
    seq_info: &SequencingInfo,
    n_seqs: usize,
    args: &Args,
) -> Command
{
    let n_locs = min(25000, n_seqs * 4).to_string();
    let mut cmd: Command;
    if seq_info.technology().are_short_reads() {
        cmd = Command::new(&args.strobealign);
        // NOTE: Provide single input FASTQ, and do not use --interleaved option.
        // This is because Strobealign starts to connect read pairs in multiple ways,
        // which produces too large output, and takes a lot of time.
        cmd.args(&[
            "-M", &n_locs,   // Try as many secondary locations as possible.
            "-N", "-1",      // Output as many secondary alignments as possible (since Strobealign 0.18).
            "--st", "0.5",   // Output secondary alignments with this score relative to best score (also since 0.18).
            "-S", "0.5",     // Try candidate sites with minimizer hits >= FLOAT * best hits.
            "-f", "0.001",
            "-k", "15",      // Use smaller minimizers to get more matches.
            "--eqx",         // Output X/= instead of M operations.
            "-r", &format!("{:.0}", seq_info.mean_read_len()),
            "-t", &args.threads.to_string(),
            "--no-progress",
            "--no-PG",
        ]);
    } else {
        cmd = Command::new(&args.minimap);
        cmd.args(&[
            "-a", // Output SAM format,
            "-x", seq_info.technology().minimap_preset(), // Set mapping preset.
            "-N", &n_locs,   // Output as many secondary alignments as possible.
            "-f", "0.05",   // Filter out 5% minimizers. Should be still enough minimizers for long reads.
            "--eqx",        // Output X/= instead of M operations.
            "-t", &args.threads.to_string(),
        ]);
    }
    cmd.arg(&ref_path).arg(&reads_path)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    cmd
}

/// Based on the basis/leave-out arguments returns a path to the fasta file, as well as a flag
/// indicating whether the file needs to be deleted later.
fn get_mapping_fasta_filename(
    locus: &LocusData,
    args: &Args,
) -> crate::Result<(PathBuf, bool)> {
    let full_fname = locus.db_dir.join(paths::LOCUS_FASTA);
    let (mut filename, is_full) = match &args.basis as &str {
        "none" => (full_fname.clone(), true),
        "auto" => (locus.db_dir.join(paths::DEFAULT_BASIS_FASTA), false),
        s => (locus.db_dir.join(format!("haplotypes-basis.{}.fa.gz", s)), false),
    };
    if !is_full && !filename.exists() {
        log::warn!("Cannot find basis haplotypes {}, using full file", ext::fmt::path(filename));
        filename = full_fname;
    }
    if !filename.exists() {
        return Err(error!(InvalidInput, "Haplotypes file {} does not exist", ext::fmt::path(filename)));
    }

    if !args.leave_out.is_empty() {
        if is_full {
            // Create a new FASTA without left-out haplotypes.
            let new_fasta_filename = locus.out_dir.join("haplotypes.fa");
            log::info!("    Copying non-left-out haplotypes to {}", ext::fmt::path(&new_fasta_filename));
            let mut fasta_writer = ext::sys::create_file(&new_fasta_filename)?;
            for (name, seq) in izip!(locus.set.contigs().names(), locus.set.seqs()) {
                seq::write_multiline_fasta(&mut fasta_writer, name.as_bytes(), seq)
                    .map_err(add_path!(new_fasta_filename))?;
            }
            return Ok((new_fasta_filename, true));
        } else {
            // Validate that only relevant haplotypes are in the basis.
            let mut fasta_reader = fastx::Reader::from_path(&filename)?;
            let mut record = Default::default();
            while fasta_reader.read_next(&mut record)? {
                let name = record.name_str()?;
                if !locus.set.contigs().contains(name) {
                    return Err(error!(InvalidInput, "Basis haplotypes file {} contains left-out haplotypes. \
                        Please, either use --basis none, or leave out haplotypes during basis construction",
                        ext::fmt::path(&filename)));
                }
            }
        }
    }
    Ok((filename, false))
}

fn map_reads(locus: &LocusData, filenames: &Filenames, bg_distr: &BgDistr, args: &Args) -> crate::Result<()> {
    if filenames.aln_filename.exists() {
        log::info!("    Skipping read mapping");
        return Ok(());
    }

    let (in_fasta, delete_after) = get_mapping_fasta_filename(locus, args)?;
    log::info!("    Mapping reads to {}", ext::fmt::path(&in_fasta));
    let start = Instant::now();
    let mut mapping_cmd = create_mapping_command(&in_fasta, &filenames.reads_filename, bg_distr.seq_info(),
        locus.set.len(), args);
    let mapping_exe = PathBuf::from(mapping_cmd.get_program().to_owned());
    let mut mapping_child = mapping_cmd.spawn().map_err(add_path!(mapping_exe))?;
    let child_stdout = mapping_child.stdout.take().unwrap();
    let mut pipe_guard = ext::sys::PipeGuard::new(mapping_exe, mapping_child);

    let mut samtools_cmd = Command::new(&args.samtools);
    samtools_cmd.args(&["view", "-b", "--no-PG"]); // Output BAM.
    if bg_distr.seq_info().technology().are_short_reads() {
        samtools_cmd.args(&["-e", "[AS] >= 50 || flag & 2304 == 0"]); // Discard secondary alignments with low score.
    }
    // if !bg_distr.insert_distr().is_paired_end() {
    //     samtools_cmd.arg("-F4"); // ignore unmapped reads in case of single-end reads.
    // }
    samtools_cmd.arg("-o").arg(&filenames.tmp_aln_filename);
    samtools_cmd.stdin(Stdio::from(child_stdout)).stdout(Stdio::piped()).stderr(Stdio::piped());

    log::debug!("    {} | {}", ext::fmt::command(&mapping_cmd), ext::fmt::command(&samtools_cmd));
    let samtools_child = samtools_cmd.spawn().map_err(add_path!(args.samtools))?;
    pipe_guard.push(args.samtools.clone(), samtools_child);
    pipe_guard.wait()?;

    log::debug!("    Finished in {}", ext::fmt::Duration(start.elapsed()));
    fs::rename(&filenames.tmp_aln_filename, &filenames.aln_filename)
        .map_err(add_path!(filenames.tmp_aln_filename, filenames.aln_filename))?;
    if delete_after {
        fs::remove_file(&in_fasta).map_err(add_path!(in_fasta))?;
    }
    Ok(())
}

/// Generates the list of genotypes and their priors.
fn generate_genotypes(
    contig_ids: &[ContigId],
    contigs: &ContigNames,
    opt_priors: Option<&HashMap<String, f64>>,
    ploidy: usize,
) -> crate::Result<Vec<GenotypeInfo>> {
    let mut genotypes = Vec::new();
    if let Some(priors_map) = opt_priors {
        assert_eq!(contig_ids.len(), contigs.len(),
            "All contig IDs must be present when priors are provided");
        genotypes.reserve_exact(priors_map.len());
        for (s, &prior) in priors_map.iter() {
            let gt = Genotype::parse(s, contigs)?;
            if prior > 0.0 || prior.is_nan() {
                return Err(error!(InvalidInput, "Invalid prior {} for genotype {}", prior, s));
            } else if gt.ploidy() != ploidy {
                return Err(error!(InvalidInput,
                    "Cannot load prior for genotype {} (expected ploidy {})", s, ploidy));
            } else if prior.is_finite() {
                genotypes.push(GenotypeInfo::new(gt, prior));
            }
        }
    } else {
        let count = ext::vec::count_combinations_with_repl(contig_ids.len(), ploidy);
        genotypes.reserve_exact(count);
        ext::vec::gen_combinations_with_repl(&contig_ids, ploidy,
            |ids| genotypes.push(GenotypeInfo::new(Genotype::new(ids, contigs), 0.0)));
    }
    Ok(genotypes)
}

/// Go through the haplotype-haplotype alignments, and store `HapAlns` and matrix of edit distances, when needed.
/// If `ref_region_and_id` is Some, loads alignments relative to ref_id.
fn process_paf(
    paf_filename: &Path,
    contig_set: &ContigSet,
    basis_contigs: &[ContigId],
    ref_region_and_id: Option<&(ReferenceRegion, ContigId)>,
    technology: Technology,
    args: &Args,
) -> crate::Result<(
    Option<Arc<HapAlns>>,
    Option<TriangleMatrix<Option<u32>>>,
    Option<Vec<Option<Cigar>>>,
)> {
    let contigs = contig_set.contigs();
    let mut opt_hap_alns = if args.transfer_div > 0.0 || ref_region_and_id.is_some() {
        Some(HapAlns::new(contig_set, args.transfer_fails, technology.are_short_reads(),
            args.transfer_compl_kmer, args.transfer_compl_frac))
    } else { None };
    let mut contig_distances = args.use_paf.then(|| TriangleMatrix::new(contigs.len(), None));
    let mut opt_alns_to_ref: Option<(ContigId, Vec<_>)> = ref_region_and_id
        .as_ref().map(|t| (t.1, vec![None; contigs.len()]));
    if opt_hap_alns.is_none() && contig_distances.is_none() && opt_alns_to_ref.is_none() {
        return Ok((None, None, None));
    }

    let mut in_basis_contigs = vec![false; contigs.len()];
    for contig_id in basis_contigs {
        in_basis_contigs[contig_id.ix()] = true;
    }

    let mut paf_file = ext::sys::open(paf_filename).map(PafFile::new)?;
    while let Some(entry) = paf_file.next_wo_tags(contigs)? {
        let PafParseResult::Entry(mut entry) = entry else { continue };
        if entry.query_id() == entry.target_id() || entry.cigar().is_none() { continue };
        if !in_basis_contigs[entry.query_id().ix()] && !in_basis_contigs[entry.target_id().ix()] { continue}

        if let Some(dists) = &mut contig_distances && let Some(d) = entry.edit_distance() {
            *dists.get_symmetric_mut(entry.query_id().ix(), entry.target_id().ix()) = Some(d);
        }
        if let Some((ref_id, alns_to_ref)) = &mut opt_alns_to_ref
            && (entry.target_id() == *ref_id || entry.query_id() == *ref_id)
            && let Some(cigar) = entry.cigar()
        {
            let (hap_id, cigar) = if entry.target_id() == *ref_id {
                (entry.query_id(), cigar.clone())
            } else {
                (entry.target_id(), cigar.invert())
            };
            alns_to_ref[hap_id.ix()] = Some(cigar);
        }
        if let Some(hap_alns) = &mut opt_hap_alns {
            hap_alns.add(&mut entry, contigs, 1.5 * args.transfer_div);
        }
    }
    if let Some(hap_alns) = &mut opt_hap_alns {
        hap_alns.create_locally_similar_lists(contigs, basis_contigs,
            args.transfer_window.expect("Window size must be defined"),
            args.transfer_step.expect("Transfer step must be defined"), args.transfer_div);
    }
    Ok((opt_hap_alns.map(Arc::new), contig_distances, opt_alns_to_ref.map(|t| t.1)))
}

fn load_ref_region(
    bed_filename: impl AsRef<Path>,
    contigs: &ContigNames,
    discarded_haplotypes: &DiscardedHaplotypes,
) -> crate::Result<(ReferenceRegion, ContigId)> {
    let bed_filename = bed_filename.as_ref();
    let region = ReferenceRegion::load(bed_filename)?;
    let Some(ref_hap) = &region.ref_hap() else {
        let mut glob_filename = bed_filename.to_path_buf();
        glob_filename.pop();
        glob_filename.pop();
        glob_filename.push("*");
        glob_filename.push(bed_filename.file_name().expect("BED file must have a basename"));
        log::error!("Cannot identify reference haplotype from {}\n    \
            Reference panel was created with older version of Locityper\n    \
            and does not have substring \"ref-hap=...\",\n    \
            You may be able to correct this by running \"sed -i 's/$/\tref-hap=NAME/' {}\"\n    \
            (replace NAME with the reference haplotype name).", bed_filename.display(),
            glob_filename.display());
        return Err(error!(InvalidInput, "BED file does not have a reference haplotype"));
    };
    let ref_id = contigs.try_get_id(ref_hap).or_else(|| discarded_haplotypes.search_for(ref_hap))
        .ok_or_else(|| error!(InvalidInput, "Cannot find reference haplotype {}", ref_hap))?;
    let ref_len = contigs.get_len(ref_id);
    if region.len() != ref_len {
        return Err(error!(InvalidData,
            "Region {}:{}-{} (len = {}) does not match {} haplotype (len = {})",
            region.chrom(), region.start() + 1, region.end(), region.len(), ref_hap, ref_len));
    }
    Ok((region, ref_id))
}

/// Writes output VCF file based on the predicted haplotypes.
fn write_vcf(
    genotyping: &solve::Genotyping,
    ref_id: ContigId,
    ref_region: &ReferenceRegion,
    alns_to_ref: &[Option<Cigar>],
    contig_set: &ContigSet,
    mut hint_vcf: Option<&mut hint_vcf::HintVcf>,
    vcf_filename: impl AsRef<Path>,
    args: &Args,
) -> crate::Result<()> {
    let Some(genotype) = genotyping.genotypes().first() else {
        log::debug!("No predicted genotype, skipping output VCF");
        return Ok(())
    };
    let mut vars = paf_vcf::VarRanges::default();
    let ref_seq = contig_set.get_seq(ref_id);
    for &id in genotype.ids() {
        if let Some(cigar) = &alns_to_ref[id.ix()] {
            let hap_seq = contig_set.get_seq(id);
            vars.add_haplotype_ranges(ref_seq, id, hap_seq, cigar)?;
        }
    }

    log::debug!("Hint VCF is set? {}", hint_vcf.is_some());
    let hint_blocks = hint_vcf.as_mut()
        .map(|vcf| vcf.fetch_blocks(ref_region, ref_seq, usize::from(args.ploidy)))
        .transpose()
        .unwrap_or_else(|e| {
            log::warn!("Could not load hint variants ({})", e.display());
            None
        }).unwrap_or_else(hint_vcf::VarBlocks::new_empty);
    log::debug!("Blocks are empty? {}", hint_blocks.is_empty());
    let groupped_haps = [((), genotype.ids().iter().copied().map(Some).collect())];
    let (_, ref_ranges) = vars.get_ref_ranges();
    let mut variants = vars.generate_variants(ref_region.start(), &ref_ranges, ref_seq, contig_set, &groupped_haps)?;

    let (sample, chrom_len): (String, Option<u32>) = hint_vcf.as_ref()
        .map(|vcf| (vcf.sample().to_string(), vcf.get_chrom_len(ref_region.chrom())))
        .unwrap_or_else(|| ("SAMPLE".to_string(), None));
    let mut header = var::create_vcf_header(ref_region.chrom(), chrom_len, std::iter::once(&sample as &str));
    if !hint_blocks.is_empty() {
        variants = hint_vcf::combine(&variants, &hint_blocks, ref_region, ref_seq, usize::from(args.ploidy),
            args.hint_params.incorporate_len)?;
        header.push_record(b"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">");
        header.push_record(b"##FORMAT=<ID=source,Number=1,Type=String,Description=\"Variant source\">");
        header.push_record(b"##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase block\">");
    }
    var::write_vcf_with_custom_data(vcf_filename, &header, &variants, hint_vcf::process_custom_data)
}

fn analyze_locus(
    locus: &LocusData,
    filenames: &Filenames,
    bg_distr: &Arc<BgDistr>,
    edit_dist_cache: &EditDistCache,
    scheme: &Arc<Scheme>,
    distr_cache: &Arc<DistrCache>,
    opt_priors: Option<&HashMap<String, f64>>,
    explicit_weights: Option<&Path>,
    hint_vcf: Option<&mut hint_vcf::HintVcf>,
    mut rng: ext::rand::XoshiroRng,
    args: &Args,
) -> crate::Result<()>
{
    log::info!("{} {}", "Analyzing".bold(), locus.set.tag().bold());
    let timer = Instant::now();
    map_reads(locus, filenames, bg_distr, &args)?;
    if args.stop_after <= StopAfter::Map {
        log::warn!("    Stopping after read mapping");
        return Ok(());
    }

    let contigs = locus.set.contigs();
    let windows_writer = if args.debug >= DebugLvl::Some {
        let windows_filename = locus.out_dir.join("windows.bed.gz");
        Some(ext::sys::create_gzip(&windows_filename)?)
    } else { None };
    let contig_infos = ContigInfos::new(&locus.set, &locus.kmer_counts, explicit_weights,
        bg_distr.depth(), &args.assgn_params, windows_writer).map(Arc::new)?;

    let bam_reader = bam::Reader::from_path(&filenames.aln_filename)?;
    let tid2contig = locs::construct_tid_to_contig_map(bam_reader.header(), contigs)?;
    let opt_paf_fname = paths::LOCUS_PAFS.iter()
        .map(|path| locus.db_dir.join(path)).filter(|path| path.exists()).next();
    let ref_region_and_id = if args.write_vcf {
        Some(load_ref_region(locus.db_dir.join(paths::LOCUS_BED), contigs, &locus.disc_haps)?)
    } else { None };
    let (hap_alns, mut contig_distances, alns_to_ref) = if let Some(paf_fname) = opt_paf_fname {
        process_paf(&paf_fname, &locus.set, &tid2contig, ref_region_and_id.as_ref(),
            bg_distr.seq_info().technology(), args)?
    } else {
        (None, None, None)
    };
    if args.write_vcf && alns_to_ref.is_none() {
        log::warn!("Cannot write VCF since there are no precomputed haplotype alignments");
    }
    let true_edit_distances = contig_distances.is_some();

    let dbg_writers = if args.debug >= DebugLvl::Full {
        locs::DbgWriters::new(&locus.out_dir, usize::from(args.threads))?
    } else {
        locs::DbgWriters::sink(usize::from(args.threads))
    };
    let all_alns = AllAlignments::load(bam_reader, tid2contig, &locus.set, &locus.kmer_counts, bg_distr,
        edit_dist_cache, &contig_infos, &hap_alns, &args.assgn_params, usize::from(args.threads), dbg_writers)?;

    if filenames.reads_filename.exists() {
        // Alignments are succesfully loaded, now we can remove file with reads.
        fs::remove_file(&filenames.reads_filename).map_err(add_path!(filenames.reads_filename))?;
    }

    let genotyping = if all_alns.reads().is_empty() {
        log::error!("[{}] No available reads", locus.set.tag());
        solve::Genotyping::empty_result(locus.set.tag().to_string(), vec![solve::GenotypingWarning::NoReads])
    } else {
        if bg_distr.insert_distr().is_paired_end() && args.debug >= DebugLvl::Full {
            let read_pairs_filename = locus.out_dir.join("read_pairs.csv.br");
            let pairs_writer = ext::sys::create_brotli(&read_pairs_filename)?;
            all_alns.write_read_pair_info::<false>(pairs_writer, contigs).map_err(add_path!(read_pairs_filename))?;
        }

        let contig_ids: Vec<ContigId> = contigs.ids().collect();
        let genotypes = generate_genotypes(&contig_ids, contigs, opt_priors, usize::from(args.ploidy))?;
        if genotypes.is_empty() {
            return Err(error!(RuntimeError, "No available genotypes for locus {}", locus.set.tag()));
        }

        let dist_filename = locus.db_dir.join(paths::DISTANCES);
        if contig_distances.is_none() && dist_filename.exists() {
            let dist_file = ext::sys::open_uncompressed(&dist_filename)?;
            let (_k, _w, mut dists) = minim_div::load_divergences_and_convert(
                dist_file, &dist_filename, locus.init_nhaps, Some)?;
            if let Some(ixs) = &locus.keep_ixs {
                dists = dists.thin_out(ixs);
            }
            contig_distances = Some(dists);
        }

        let data = Arc::new(solve::Data {
            scheme: Arc::clone(scheme),
            contigs: Arc::clone(contigs),
            contig_distances, true_edit_distances,
            distr_cache: Arc::clone(distr_cache),
            assgn_params: args.assgn_params.clone(),
            debug: args.debug,
            threads: usize::from(args.threads).min(genotypes.len()),
            is_paired_end: bg_distr.insert_distr().is_paired_end(),
            all_alns, genotypes, contig_infos,
            ref_region_and_id: None, // Remove `: None` if want to output ref BAM.
        });
        solve::solve(&data, bg_distr, &locus.out_dir, &mut rng)?
    };

    let res_filename = locus.out_dir.join(paths::RES_JSON);
    let mut res_writer = ext::sys::create_gzip(&res_filename)?;
    genotyping.to_json().write_pretty(&mut res_writer, 4).map_err(add_path!(res_filename))?;

    if let Some(alns_to_ref) = alns_to_ref && let Some((ref_region, ref_id)) = ref_region_and_id {
        write_vcf(&genotyping, ref_id, &ref_region, &alns_to_ref, &locus.set, hint_vcf,
            locus.out_dir.join("res.vcf.gz"), args)?;
    }
    super::write_success_file(locus.out_dir.join(paths::SUCCESS))?;
    log::info!("    [{}] Successfully finished in {}", locus.set.tag(), ext::fmt::Duration(timer.elapsed()));
    Ok(())
}

pub(super) fn run(argv: &[String]) -> crate::Result<()> {
    let mut args = parse_args(argv)?;
    args.in_files.fill_from_inlist()?;
    let mut args = args.validate()?;

    super::greet();
    let timer = Instant::now();
    let mut rng = ext::rand::init_rng(args.seed, true);
    let out_dir = args.output.clone().unwrap();
    ext::sys::mkdir(&out_dir)?;
    ext::sys::mkdir(&out_dir.join(paths::LOCI_DIR))?;

    let preproc_path = args.preproc.clone().unwrap();
    let bg_distr = if let Some("gz") = preproc_path.extension().and_then(std::ffi::OsStr::to_str) {
        BgDistr::load_from(&preproc_path, None)
    } else {
        BgDistr::load_from(&preproc_path.join(paths::BG_DISTR), Some(&preproc_path.join(paths::SUCCESS)))
    }.map(Arc::new)?;

    if let Some(depth) = bg_distr.opt_depth() {
        args.assgn_params.set_tweak_size(depth.window_size())?;
    } else if args.stop_after > StopAfter::Map {
        return Err(error!(InvalidInput, "Background read depth undefined"));
    }
    let tech = bg_distr.seq_info().technology();
    args.set_transfer_window(bg_distr.seq_info().mean_read_len())?;
    let recr_params = recruit::Params::new(
        args.minimizer_kw,
        args.match_frac.unwrap_or_else(|| tech.default_match_frac(bg_distr.insert_distr().is_paired_end())),
        args.match_len, args.thresh_kmer_count)?;
    if args.assgn_params.unmapped_penalty.is_nan() {
        args.assgn_params.unmapped_penalty = model::default_unmapped_penalty(tech);
    }
    if args.assgn_params.prob_diff.is_nan() {
        args.assgn_params.prob_diff = args.assgn_params.unmapped_penalty.abs() + Ln::from_log10(1.0);
    }

    let edit_dist_cache = EditDistCache::new(bg_distr.error_profile(),
        args.edit_thresh.clone().unwrap_or_else(|| EditThresh::default_for(tech)));
    edit_dist_cache.describe_with(bg_distr.seq_info().mean_read_len());

    validate_param!(args.in_files.has_indexed_alignment()
        || bg_distr.insert_distr().is_paired_end() == args.in_files.is_paired_end(),
        "Paired-end/Single-end status does not match background data");
    if tech.are_short_reads() {
        args.strobealign = ext::sys::find_exe(args.strobealign)?;
    } else {
        args.minimap = ext::sys::find_exe(args.minimap)?;
    }

    let priors = args.priors.as_ref().map(|path| load_priors(path)).transpose()?;
    let loci = load_loci(&args.databases, &out_dir, &args.subset_loci, args.rerun, &args.leave_out)?;
    if loci.is_empty() {
        return Ok(());
    }
    let explicit_weights = args.reg_weights.as_ref().map(|path| load_explicit_weights(path, &loci)).transpose()?;
    let loci: Vec<_> = loci.into_iter()
        .map(|locus_data| {
            let filenames = Filenames::new(&locus_data.out_dir);
            (locus_data, filenames)
        }).collect();
    recruit_reads(&loci, &bg_distr, &args, recr_params)?;
    if args.stop_after <= StopAfter::Recruit {
        log::warn!("Stopping after read recruitment");
        return Ok(());
    }

    let mut hint_vcf = args.hint_vcf.as_ref()
        .map(|filename| hint_vcf::HintVcf::new(filename, args.hint_params.clone()))
        .transpose()?;
    let scheme = Arc::new(Scheme::parse(&args.solvers)?);
    let distr_cache = Arc::new(DistrCache::new(&bg_distr, &args.assgn_params.alt_cn));
    let mut successes = 0;
    for (i, (locus, filenames)) in loci.iter().enumerate() {
        // Remove to get ownership of the locus priors.
        let locus_priors = priors.as_ref().and_then(|priors| priors.get(locus.set.tag()));
        if priors.is_some() && locus_priors.is_none() {
            log::warn!("Priors for locus {} are not found. Assuming equal priors", locus.set.tag());
        }
        let locus_weights = explicit_weights.as_ref().and_then(|paths| paths[i].as_ref().map(|path| path as &Path));
        if explicit_weights.is_some() && locus_weights.is_none() {
            log::warn!("Explicit weights for locus {} are not found. Assuming no weights", locus.set.tag());
        }

        let rng_clone = rng.clone();
        // Jump over 2^192 random numbers. This way, all loci have independent random numbers.
        rng.long_jump();
        match analyze_locus(locus, filenames, &bg_distr, &edit_dist_cache, &scheme, &distr_cache,
                locus_priors, locus_weights, hint_vcf.as_mut(), rng_clone, &args) {
            Err(e) => log::error!("Error in locus {}: {}", locus.set.tag(), e.display()),
            Ok(()) => successes += 1,
        }
    }
    let nloci = loci.len();
    if successes == 0 {
        log::error!("Failed at {} loci", nloci);
    } else if successes < nloci {
        log::warn!("Successfully analysed {} loci, failed at {} loci", successes, nloci - successes);
    } else {
        log::info!("Successfully analysed {} loci", successes);
    }
    log::info!("Total time: {}", ext::fmt::Duration(timer.elapsed()));
    Ok(())
}
