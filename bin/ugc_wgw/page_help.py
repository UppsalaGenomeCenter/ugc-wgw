"""The words that explain the pages: what each QC flag means and what to do about it, and what each metric of the
cohort's distributions measures and what moves it. Shown on the pages themselves (the flag tables, the cohort page's
"Needs attention" list, the notes under the charts), so that a reader who did not run the pipeline can act on them.

FLAG_HELP repeats the tables of docs/guide/13-qc-flags.md word for word (tests/docs checks that the two agree): the
guide is where a flag is documented, this is where the pages take the same words from. Text may hold `code` spans."""
from __future__ import annotations

import html
import re

# flag -> (raised when, what to do)
FLAG_HELP: dict[str, tuple[str, str]] = {
    'low_depth': ('Mean depth is below the floor.',
                  'Top up the sample or accept it knowingly; cohort statistics count it like any member.'),
    'low_mapped': ('The share of mapped reads is below the floor.',
                   'Suspect the wrong species or a contaminated library; check the reads section.'),
    'low_read_quality': ('Median read quality is below the floor.',
                         'A sequencing-run problem; ask the facility.'),
    'sex_not_inferred': ('No source (sheet, coverage, somalier) could sex the sample, so sawfish and TRGT ran with the XX default. A warning when only the coverage inference is missing.',
                         "Add the sex to the sample sheet and rerun the sample's per-sample stage."),
    'sex_mismatch': ('The sex sources disagree; the message names each source and what the run used.',
                     'A sample swap or a sheet error until shown otherwise: check the identity section of the cohort page.'),
    'tool_status': ('A targeted caller reported a problem: kivvi without reads, mitorsaw without haplotypes.',
                    'Usually low coverage at that region; read the message, the rest of the sample is unaffected.'),
    'paraphase_coverage': ('Paraphase could not call one or more of its regions for lack of coverage; the message names them (the chrY regions of a sample without a Y chromosome are not counted).',
                           'Usual for a region or two at 20x: the region has no copy number for this sample and nothing else is affected. Many regions in one sample: look at its depth.'),
    'mito_unexplained_high': ("mitorsaw's haplotypes leave too much of the fingerprint reads unexplained: contamination or a nuclear copy of mitochondrial DNA.",
                              'Check `het_outlier` and `related_hub` for the same member.'),
    'imprinting_anomalous': ("An imprinting region lost its expected allele-specific methylation without a QC warning of MethBat's own; the message names the regions.",
                             "A finding to follow up, not a sample problem: look at the region in the member's methylation section."),
    'external_input': ('The sample entered as an aligned BAM, or as a BAM with its calls: that part was made outside the project.',
                       'Nothing; the run manifest names the files.'),
    'messages': ('The workflow wrote messages (for example "fail reads included").',
                 'Read them at the bottom of the sample page.'),
    'parser_warnings': ('A result file could not be summarised.',
                        "Report it: the file's format changed or the run is incomplete."),
    'asm_flagger_err': ('Flagger marks too much of the assembly as erroneous, duplicated or collapsed.',
                        'Do not put the sample into a pangenome cohort.'),
    'asm_hap_length': ("A haplotype's total length is outside the expected range.",
                       'Do not put the sample into a pangenome cohort.'),
    'asm_switch_error': ("A trio-binned haplotype's switch-error rate is too high.",
                         'Check that the parents are the right samples.'),
    'asm_reliable_fraction': ('Too little of the reference is reliably assembled.',
                              'Coverage is the usual cause.'),
    'asm_het_loss': ("Too many of the sample's read-based heterozygous sites are homozygous or missing in the assembly: collapsed haplotypes.",
                     "Do not use the assembly's genotypes."),
    'asm_concordance_low': ("The assembly disagrees with the sample's own read-based SNVs; a swap scores 0.5 to 0.7.",
                            'Treat as a sample swap between the assembly and the reads.'),
    'asm_karyotype_mismatch': ("The sheet's sex and the assembly's karyotype disagree.",
                               'A sample swap or a sheet error until shown otherwise, as `sex_mismatch`: check the identity section of the cohort page.'),
    'asm_karyotype_unknown': ('Too little non-PAR chrX assembled to tell: the sample joins no sex stratum of the pangenome frequencies.',
                              'Nothing, unless strata matter.'),
    'duplicate': ('A pair is the same individual by relatedness: a re-delivered sample or monozygotic twins.',
                  'Keep one; `--pass-on identity` drops the later one in the sheet.'),
    'pedigree_mismatch': ('A parent-child pair the sheet declares is not related like one.',
                          'A sheet error as often as a swap: check the pedigree first.'),
    'related_hub': ('A member is related, without a pedigree link, to many members: contamination makes a sample look related to everyone. Its partners are not flagged on its account. The partners are counted from a relatedness of 0.1, below the `related` warning: a mildly mixed sample has its partners between 0.1 and 0.2.',
                    'Exclude the member; expect `het_outlier` on it too.'),
    'related': ('An undeclared pair is related (neither member a hub).',
                'Declare the relation in the sheet, or keep one member for unrelated-cohort statistics.'),
    'het_outlier': ("The member's heterozygosity ratio is far from the cohort's.",
                    'Contamination or a sample mix when high; consanguinity or ancestry when low.'),
    'methyl_outlier': ('The member has many more methylation events against the cohort background than the others (`cohort_methyl`).',
                       'Check `cell_composition_outlier` first: another mixture of cells differs at many regions.'),
    'cell_composition_outlier': ("The member's cell-type composition is far from the cohort's median composition (`cohort_methyl`'s deconvolution).",
                                 'Another tissue or sample type, a cell line, contamination, or an unusual blood picture.'),
    'tr_outlier_count_high': ('The member has many more expansion outliers at ordinary tandem-repeat loci than the others (`cohort_tr`).',
                              'An ancestry that is rare in the cohort, or a lower depth than the others; only then a sample problem.'),
}

# metric (a key of summary_cohort.MEMBER_METRICS) -> what it measures, what moves it, what an odd value means
METRIC_HELP: dict[str, str] = {
    "depth_mean": "Mean read depth over the genome (mosdepth). Everything else follows it: variant recall, phasing and "
                  "assembly all fall with depth. Below the threshold the sample fails.",
    "mapped_pct": "Share of the reads that align to the reference. HiFi reads of a human sample align almost "
                  "completely; a lower share points to another species or a contaminated library.",
    "read_q_median": "Median quality of the reads (Phred scale, from the reads' own values). A property of the "
                     "sequencing run, not of the sample.",
    "read_n50": "Read length N50: half of the bases are in reads at least this long. It follows the library's "
                "fragment size; longer reads give longer phase blocks and more contiguous assemblies.",
    "snv": "SNVs in the sample's small-variant calls. The count follows ancestry (more in a genome further from the "
           "reference) and depth; a low count at an ordinary depth is unusual.",
    "indel": "Indels in the sample's small-variant calls. More sensitive to depth and read quality than the SNV count.",
    "tstv": "Transitions over transversions among the SNVs. Close to 2 over a whole human genome; a lower ratio means "
            "more false SNVs.",
    "hethom": "Heterozygous over homozygous-alternate genotypes. It follows ancestry and consanguinity; a high ratio "
              "can mean contamination (`het_outlier`), a low one long runs of homozygosity.",
    "sv_total": "Structural variants called from the reads (sawfish), all types. Falls with depth and read length.",
    "phased_bp": "Bases inside phase blocks (HiPhase).",
    "block_ng50": "Phase block NG50: half of the genome is in blocks at least this long. It follows read length and "
                  "heterozygosity; runs of homozygosity break blocks.",
    "trgt_genotyped": "Tandem-repeat loci of the catalog that TRGT genotyped. The catalog is the same for every "
                      "sample, so the count shows how many loci had spanning reads: it falls with depth.",
    "cpg": "CpG sites with a 5mC call in the combined pileup. Falls with depth; none at all means the reads carry no "
           "methylation tags.",
    "roh_total": "Total length of the runs of homozygosity on the autosomes (bcftools roh; chrX is left out, being one "
                 "run in a sample with one X). High in a consanguineous sample; one very "
                 "long run can be uniparental disomy or a large deletion.",
    "chrx_ratio": "Depth on chrX over the autosomes: about 1 with two X chromosomes, about 0.5 with one. A member is "
                  "compared with the members of its own sex.",
    "chry_ratio": "Depth on chrY over the autosomes: near 0 without a Y chromosome. A member is compared with the "
                  "members of its own sex.",
    "mito_unexplained": "Share of the mitochondrial fingerprint reads that mitorsaw's haplotypes do not explain. "
                        "Above the threshold: contamination, or a nuclear copy of mitochondrial DNA.",
    "mt_heteroplasmic": "Heteroplasmic sites on chrM (mitorsaw, after collapsing its haplotypes).",
    "asm_hap_length_min": "Total length of the shorter assembled haplotype. A human haplotype is about 3 Gb; below the "
                          "range the assembly is partial.",
    "asm_hap_length_max": "Total length of the longer assembled haplotype; above the range it holds extra sequence.",
    "asm_ng50_min": "Contig NG50 of the less contiguous haplotype: half of the genome's length is in contigs at least "
                    "this long. It follows read length and depth.",
    "asm_contigs": "Contigs of both haplotypes together. Fewer is more contiguous.",
    "asm_flagger_non_hap": "Share of the diploid assembly that Flagger marks as erroneous, duplicated or collapsed, "
                           "from the coverage of the sample's own reads on it.",
    "asm_reliable_fraction": "Share of the reference that both haplotypes cover outside Flagger's flagged regions. "
                             "Coverage is the usual cause of a low value.",
    "asm_concordance": "Agreement between the assembly's SNV genotypes and the sample's read-based ones where both "
                       "call. A swap between the reads and the assembly scores 0.5 to 0.7.",
    "asm_het_loss": "Share of the read-based heterozygous SNVs that are homozygous or missing in the assembly: "
                    "collapsed haplotypes.",
    "asm_switch_max": "Switch-error rate of the worse haplotype of a trio-binned assembly, against the parents.",
    "asm_dipcall_snvs": "SNVs in the assembly's calls against the reference (dipcall).",
    "asm_dipcall_hethom": "Heterozygous over homozygous-alternate genotypes in the assembly's calls (dipcall).",
    "asm_pav_records": "Variant records PAV writes from the assembly, all types and sizes.",
    "asm_pav_sv_pass": "Structural variants of 50 bp and more that pass PAV's filters.",
    "asm_dipcall_pass_fraction": "Share of dipcall's records without a filter flag.",
    "asm_telo_contigs": "Contigs with telomere repeats at both ends, in the haplotype that has more of them: "
                        "chromosomes assembled end to end.",
    "asm_chrx_fraction": "Assembled sequence on chrX outside the pseudo-autosomal regions, both haplotypes together, over "
                         "the length of chrX: about 2 with two X chromosomes, about 1 with one. A member is compared with "
                         "the members of its own sex.",
    "asm_chry_fraction": "Assembled sequence on chrY outside the pseudo-autosomal regions over the length of chrY: near 0 "
                         "without a Y chromosome. A member is compared with the members of its own sex.",
}

_CODE = re.compile(r"`([^`]+)`")


def inline(text: str) -> str:
    """Escaped HTML of a help text, its `code` spans as <code>."""
    return _CODE.sub(r"<code>\1</code>", html.escape(text, quote=False))


def flag_meaning(code: str) -> str:
    return FLAG_HELP.get(code, ("", ""))[0]


def flag_action(code: str) -> str:
    return FLAG_HELP.get(code, ("", ""))[1]
