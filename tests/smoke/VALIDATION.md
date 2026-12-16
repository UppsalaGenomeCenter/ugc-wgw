# Truth-set scores of the smoke's HG002

One row per route and scoring run of `tests/smoke/run.sh validate`: the
smoke's HG002 (chr20, 48.7x) against the Genome in a Bottle HG002 v5.0q
benchmark for GRCh38, restricted to chr20 (`references.lock` entry
`ugc-wgw-truth`). Small variants: PASS records where the member carries an
alternate allele, genotype match inside the small-variant benchmark regions
with aardvark 1.1.0 (recall / precision / F1). Structural variants of 50 bp
and more: `truvari bench --passonly --pick ac` inside the SV benchmark
regions, then `truvari refine`, which GIAB recommends for this benchmark
because it keeps complex SVs whose representations differ between callers.
`singleton` is DeepVariant's own call set; `downstream` is the member's
slice of the GLnexus joint VCF.

The numbers are a record, not a gate: no floor is set until a few releases
have shown the run-to-run spread (`--min-f1` exists for then). They are for
chr20 of one genome at 48.7x; v5.0q is a harder benchmark than v4.2.1 (it
includes tandem repeats and complex regions), so the indel and SV figures
are lower than the ones quoted against older truth sets.

Run it before each tag and after each upstream sync, and add the rows.

| date | ugc-wgw | upstream | run | small-variant caller | SV caller | SNV R / P / F1 | indel R / P / F1 | SV bench R / P / F1 | SV refine R / P / F1 | SV GT concordance (bench) |
|---|---|---|---|---|---|---|---|---|---|---|
| 2026-11-11 | 0.16.0 | v4.0.0 | HG002 singleton (chr20) | DeepVariant 1.10.0 | sawfish 2.3.0 | 0.9983 / 0.9988 / 0.9985 | 0.9503 / 0.9495 / 0.9499 | 0.8092 / 0.8671 / 0.8372 | 0.9252 / 0.9314 / 0.9283 | 0.9077 |
| 2026-11-11 | 0.16.0 | v4.0.0 | HG002 downstream (chr20) | GLnexus v1.4.3-0-gcecf42e | sawfish 2.3.0 | 0.9964 / 0.9990 / 0.9977 | 0.9288 / 0.9497 / 0.9391 | 0.8092 / 0.8671 / 0.8372 | 0.9252 / 0.9314 / 0.9283 | 0.9077 |
| 2026-11-11 | 0.17.0 | v4.0.0 | HG002 singleton (chr20) | DeepVariant 1.10.0 | sawfish 2.3.0 | 0.9983 / 0.9988 / 0.9985 | 0.9503 / 0.9495 / 0.9499 | 0.8092 / 0.8671 / 0.8372 | 0.9252 / 0.9314 / 0.9283 | 0.9077 |
| 2026-11-11 | 0.17.0 | v4.0.0 | HG002 downstream (chr20) | GLnexus v1.4.3-0-gcecf42e | sawfish 2.3.0 | 0.9964 / 0.9990 / 0.9977 | 0.9288 / 0.9497 / 0.9391 | 0.8092 / 0.8671 / 0.8372 | 0.9252 / 0.9314 / 0.9283 | 0.9077 |

The smoke runs before a release's version bump, so a row carries the
version its runs were made at: the 0.16.0 rows are the smoke of the 0.17.0
release (sawfish 2.3.0 as the default), the 0.17.0 rows the smoke of
0.18.0. Identical scores across the two are expected: no caller changed
between them.

The smoke of 0.19.0 (rows at 0.18.0, as above), with the routes a project
can choose since that release: the first row is the default (pbmm2 and
DeepVariant), the second pbdv on the same alignments, the third pbweave
and pbdv. The run column names the aligner when it is not pbmm2; the
caller comes from the run manifest's `tools` block, because pbdv writes
DeepVariant's own VCF header. All three use the same truth, regions and
scorers.

| date | ugc-wgw | upstream | run | small-variant caller | SV caller | SNV R / P / F1 | indel R / P / F1 | SV bench R / P / F1 | SV refine R / P / F1 | SV GT concordance (bench) |
|---|---|---|---|---|---|---|---|---|---|---|
| 2026-11-11 | 0.18.0 | v4.0.0 | HG002 singleton (chr20) | DeepVariant 1.10.0 | sawfish 2.3.0 | 0.9983 / 0.9988 / 0.9985 | 0.9503 / 0.9495 / 0.9499 | 0.8092 / 0.8671 / 0.8372 | 0.9252 / 0.9314 / 0.9283 | 0.9077 |
| 2026-11-11 | 0.18.0 | v4.0.0 | HG002 singleton (chr20) | pbdv (gpu; DeepVariant 1.10.0 model) | sawfish 2.3.0 | 0.9983 / 0.9988 / 0.9985 | 0.9502 / 0.9494 / 0.9498 | 0.8092 / 0.8671 / 0.8372 | 0.9252 / 0.9314 / 0.9283 | 0.9077 |
| 2026-11-11 | 0.18.0 | v4.0.0 | HG002 singleton (chr20, pbweave) | pbdv (gpu; DeepVariant 1.10.0 model) | sawfish 2.3.0 | 0.9979 / 0.9988 / 0.9984 | 0.9515 / 0.9488 / 0.9502 | 0.8067 / 0.8693 / 0.8368 | 0.9239 / 0.9325 / 0.9282 | 0.9091 |
| 2026-11-12 | 0.19.0 | v4.0.0 | HG002 singleton (chr20, pbweave) | DeepVariant 1.10.0 | sawfish 2.3.0 | 0.9979 / 0.9988 / 0.9984 | 0.9516 / 0.9488 / 0.9502 | 0.8067 / 0.8693 / 0.8368 | 0.9239 / 0.9325 / 0.9282 | 0.9091 |

The last row is the fourth combination, pbweave with DeepVariant (`eval
pbweave`): the same scores as pbweave with pbdv, so the small shift from
the default route is the aligner's.

The smoke of 0.24.0 (rows at 0.23.4, as above), the first on upstream
v4.1.0: every per-sample task recomputed (upstream changed the text of
all of them), sawfish is 2.3.1.

| date | ugc-wgw | upstream | run | small-variant caller | SV caller | SNV R / P / F1 | indel R / P / F1 | SV bench R / P / F1 | SV refine R / P / F1 | SV GT concordance (bench) |
|---|---|---|---|---|---|---|---|---|---|---|
| 2026-11-18 | 0.23.4 | v4.1.0 | HG002 singleton (chr20) | DeepVariant 1.10.0 | sawfish 2.3.1 | 0.9983 / 0.9988 / 0.9985 | 0.9503 / 0.9495 / 0.9499 | 0.8092 / 0.8671 / 0.8372 | 0.9252 / 0.9314 / 0.9283 | 0.9077 |
| 2026-11-18 | 0.23.4 | v4.1.0 | HG002 downstream (chr20) | GLnexus v1.4.3-0-gcecf42e | sawfish 2.3.1 | 0.9964 / 0.9990 / 0.9977 | 0.9288 / 0.9497 / 0.9391 | 0.8092 / 0.8671 / 0.8372 | 0.9252 / 0.9314 / 0.9283 | 0.9077 |

Every score equals the default route's of 0.17.0 and 0.18.0 to the fourth
decimal. The call sets are not byte-identical to the earlier run's: the
alignments are (read placements checked), but DeepVariant, unchanged in
image and command, differs in 78 to 89 PASS records of 155,567 for HG002
(upstream's new `docs/determinism.md` is about this), and sawfish 2.3.1
differs from 2.3.0 in one breakend pair and one insertion's length at
chr20:28.56 Mb in two of the four members.

pblab 20261126b (0.27.0 in development; `run.sh eval pblab`): pbalign,
the renamed pbweave, with pbdv on a GPU. The scores are those of pbweave
with pbdv on 2026-11-11, with sawfish 2.3.1 behind it now.

| date | ugc-wgw | upstream | run | small-variant caller | SV caller | SNV R / P / F1 | indel R / P / F1 | SV bench R / P / F1 | SV refine R / P / F1 | SV GT concordance (bench) |
|---|---|---|---|---|---|---|---|---|---|---|
| 2026-11-29 | 0.26.0 | v4.1.0 | HG002 singleton (chr20, pbalign) | pbdv (gpu; DeepVariant 1.10.0 model) | sawfish 2.3.1 | 0.9979 / 0.9988 / 0.9984 | 0.9516 / 0.9488 / 0.9502 | 0.8067 / 0.8668 / 0.8357 | 0.9239 / 0.9284 / 0.9261 | 0.9091 |

pblab 20261201b (0.29.0 in development; `run.sh eval pblab`): pbalign
with the tie fix of 20261130b, pbdv on a GPU. The scores are those of
20261126b to the last digit.

| date | ugc-wgw | upstream | run | small-variant caller | SV caller | SNV R / P / F1 | indel R / P / F1 | SV bench R / P / F1 | SV refine R / P / F1 | SV GT concordance (bench) |
|---|---|---|---|---|---|---|---|---|---|---|
| 2026-12-02 | 0.28.0 | v4.1.0 | HG002 singleton (chr20, pbalign) | pbdv (gpu; DeepVariant 1.10.0 model) | sawfish 2.3.1 | 0.9979 / 0.9988 / 0.9984 | 0.9516 / 0.9488 / 0.9502 | 0.8067 / 0.8668 / 0.8357 | 0.9239 / 0.9284 / 0.9261 | 0.9091 |

pblab 20261210 (1.1.0; `run.sh eval pblab`): the scores of the three
releases before it.

| date | ugc-wgw | upstream | run | small-variant caller | SV caller | SNV R / P / F1 | indel R / P / F1 | SV bench R / P / F1 | SV refine R / P / F1 | SV GT concordance (bench) |
|---|---|---|---|---|---|---|---|---|---|---|
| 2026-12-16 | 1.1.0 | v4.1.0 | HG002 singleton (chr20, pbalign) | pbdv (gpu; DeepVariant 1.10.0 model) | sawfish 2.3.1 | 0.9979 / 0.9988 / 0.9984 | 0.9516 / 0.9488 / 0.9502 | 0.8067 / 0.8668 / 0.8357 | 0.9239 / 0.9284 / 0.9261 | 0.9091 |

pblab 20261204 (after 0.30.0; `run.sh eval pblab`): a faster pbalign that
places every read where 20261201b did, a new pbdv build. The scores are
the same once more.

| date | ugc-wgw | upstream | run | small-variant caller | SV caller | SNV R / P / F1 | indel R / P / F1 | SV bench R / P / F1 | SV refine R / P / F1 | SV GT concordance (bench) |
|---|---|---|---|---|---|---|---|---|---|---|
| 2026-12-04 | 0.30.0 | v4.1.0 | HG002 singleton (chr20, pbalign) | pbdv (gpu; DeepVariant 1.10.0 model) | sawfish 2.3.1 | 0.9979 / 0.9988 / 0.9984 | 0.9516 / 0.9488 / 0.9502 | 0.8067 / 0.8668 / 0.8357 | 0.9239 / 0.9284 / 0.9261 | 0.9091 |
