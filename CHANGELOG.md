# Changelog

## [0.3.0](https://github.com/bihealth/svirlpool/compare/v0.2.0...v0.3.0) (2026-12-07)

The version used for the Svirlpool callsets of the revised manuscript
(evaluated at commit 82621f3 on `fix/all-fixes-integration`).

### ⚠ BREAKING CHANGES

* Databases and consensus records that carry the removed per-read size-distortion noise model are no longer read; rerun `svirlpool run`.
* The no-op flags `--max_cohens_d`, `--scale-by-complexity-factor` (sv-calling), `--distance-scale`, `--falloff` (consensus-align) and `--min-alt-reads` (run) are removed and refused.

### Features

* **sv-calling:** core-alignment merge on by default; the same allele is judged by core-vs-core alignment (`--no-core-alignment-merge` to switch off)
* **sv-calling:** haplotype-aware vertical merge is the default; the merge size test is one floored relative bound (0.1 of the larger size)
* **sv-calling:** `--merge-audit`, `--no-vertical-merge` and `--size-gates` for grading merge decisions
* **consensus:** phased clustering, the balanced clustering strategy and lamassemble-onestrand are the defaults; lamassemble runs in-process
* **consensus:** read selection for crowded candidate regions (`--read-selection-factor`), escalation level by assembly size, deterministic budgets (`--max-assembly-bp`, adaptive LAST `-m`) and an optional `--container-time-limit`
* **consensus:** padded consensus headers say where the core lies
* **candidate_regions:** concordant signal seeds and a satellite rule for tandem repeats
* **run:** expose `--cutoff-median-readcount-per-region` and `--cn-override`; log lamassemble failures unconditionally

### Bug Fixes

* **genotyping:** score genotypes in log space and emit PL/GP; report missing evidence as a no-call instead of a confident 0/0; cap GQ at the declared ceiling; renormalise the posterior after a multi-assembly override
* **genotyping:** give insertions the breakpoint-placement margin and read their copy number from the CN track
* **merging:** the size-similarity tolerance is a true fractional bound; a degenerate size population is not an effect size
* **SVpatterns:** weight distortions by consensus-local distance
* **consensus:** pad at the outermost anchored junction and join the padding flanks where their reads leave the consensus; orient inversion reads for phasing by shared k-mers
* **consensus:** containers without a consensus no longer fail on reads dropped by read selection; append to the diagnostics log instead of truncating it
* **consensus_align:** check size-distortion values, not dict length; no IndexError on breakends at the core interval border
* **sv-calling:** merge only nearby same-type indel fragments horizontally
* **signalprocessing:** skip reference contigs absent from the alignments and reject alignments on contigs missing from the reference
* **reproducibility:** sort every set-derived order that reaches persisted output, so the output is deterministic
* **mendel:** strict inheritance, sex chromosomes from the PED and the build; a no-call is its own Mendelian outcome

### Performance

* **consensus:** vectorised phasing all-vs-all with masked repeat seeds and BLAS products; heavy containers skip to the last escalation level
* **candidate_regions:** signal support per read inside tandem repeats
* **core-alignment-merge:** align only 5 kb around a core's SVs and reuse the inverted alignment

## [0.2.0](https://github.com/bihealth/svirlpool/compare/v0.1.2...v0.2.0) (2026-06-29)


### Features

* precision improvements ([#62](https://github.com/bihealth/svirlpool/issues/62)) ([f21f136](https://github.com/bihealth/svirlpool/commit/f21f13647f41ca3773b33508ac170ea96c86d668))


### Bug Fixes

* release blocked by imspossible pixi lock update ([#65](https://github.com/bihealth/svirlpool/issues/65)) ([9026c20](https://github.com/bihealth/svirlpool/commit/9026c2067ced152520a4efc7b9bbdde9e4e429a8))

## [0.1.2](https://github.com/bihealth/svirlpool/compare/v0.1.1...v0.1.2) (2026-02-25)


### Bug Fixes

* candidate regions clumping ([#57](https://github.com/bihealth/svirlpool/issues/57)) ([6aadd92](https://github.com/bihealth/svirlpool/commit/6aadd92e84863f84bb191f353afeb3861a3738d4))
* move release-PR guard to step level and drop --no-install ([#61](https://github.com/bihealth/svirlpool/issues/61)) ([0405e71](https://github.com/bihealth/svirlpool/commit/0405e71a0671ab6c165310dc8092e795e9b755bd))
* skip implicit pixi install before lockfile regeneration ([#59](https://github.com/bihealth/svirlpool/issues/59)) ([c8c8787](https://github.com/bihealth/svirlpool/commit/c8c878749d01c2e4b7c27d4a6792c580060c6cc4))

## [0.1.1](https://github.com/bihealth/svirlpool/compare/v0.1.0...v0.1.1) (2026-02-05)


### Bug Fixes

* close unclosed file handles in consensus module ([#54](https://github.com/bihealth/svirlpool/issues/54)) ([d2b2876](https://github.com/bihealth/svirlpool/commit/d2b28761d2e234922b93fa236054bf6557b34dea))

## [0.0.0](https://github.com/bihealth/svirlpool/compare/v0.0.0...v0.0.0) (2026-02-03)


### Features

* add Docker builds ([#37](https://github.com/bihealth/svirlpool/issues/37)) ([#38](https://github.com/bihealth/svirlpool/issues/38)) ([55c61df](https://github.com/bihealth/svirlpool/commit/55c61df5e0e5f11838f9589582c53fc23c52f32b))
* migrate code from old repository ([#7](https://github.com/bihealth/svirlpool/issues/7)) ([2c68d5f](https://github.com/bihealth/svirlpool/commit/2c68d5f3889e93e1c2bdac0ecad789bb777d0141))
* support different hg38 flavours ([#29](https://github.com/bihealth/svirlpool/issues/29)) ([ee7f71b](https://github.com/bihealth/svirlpool/commit/ee7f71b0cdaabfb5dcd14914b841304d4a818848))


### Bug Fixes

* add --directory flag to snakemake to prevent writing to docker home ([#47](https://github.com/bihealth/svirlpool/issues/47)) ([b7fecd0](https://github.com/bihealth/svirlpool/commit/b7fecd0f5c40fd1616a2a88f6c23eed3e339981f))
* allowed mismatching chr names in mononucleotide filtering for re… ([#30](https://github.com/bihealth/svirlpool/issues/30)) ([3821344](https://github.com/bihealth/svirlpool/commit/3821344e822bf7692243e3a660a60e60e9667d52))
* HG30 sv calling feasible due to performance gains ([#28](https://github.com/bihealth/svirlpool/issues/28)) ([6d9ae6c](https://github.com/bihealth/svirlpool/commit/6d9ae6c1ee402c08b5f6da06fade8b5be93bfbcd))
* inversion calling (34) ([#36](https://github.com/bihealth/svirlpool/issues/36)) ([aa3cc2d](https://github.com/bihealth/svirlpool/commit/aa3cc2d4ca8aa258ab9d0dd2f9bdf42c2542659c))


### Documentation

* added-description-how-to-run-on-real-data ([#16](https://github.com/bihealth/svirlpool/issues/16)) ([f34ed06](https://github.com/bihealth/svirlpool/commit/f34ed06f39ae1c0242c50cb57acb55f2b55314d9))
* documenting vcf creation ([#9](https://github.com/bihealth/svirlpool/issues/9)) ([#10](https://github.com/bihealth/svirlpool/issues/10)) ([9335a4a](https://github.com/bihealth/svirlpool/commit/9335a4abb8f803c39459492a1e32b1f20193542e))
* illustration for README ([#2](https://github.com/bihealth/svirlpool/issues/2)) ([678a52a](https://github.com/bihealth/svirlpool/commit/678a52ac2ab2f94426dfe960ede5fdc780d0bee0))
* Update README with BioRXiv preprint link ([#18](https://github.com/bihealth/svirlpool/issues/18)) ([c261517](https://github.com/bihealth/svirlpool/commit/c2615172aa0cf609df2b12fac1cdb51de659b605))


### Continuous Integration

* add update-lockfile CI workflow ([#44](https://github.com/bihealth/svirlpool/issues/44)) ([ed35688](https://github.com/bihealth/svirlpool/commit/ed35688b8feae3b3a094c2d3f1f2f018ec744450))

## [0.0.0](https://github.com/bihealth/svirlpool/compare/v0.0.0...v0.0.0) (2025-12-21)


### Features

* add Docker builds ([#37](https://github.com/bihealth/svirlpool/issues/37)) ([#38](https://github.com/bihealth/svirlpool/issues/38)) ([55c61df](https://github.com/bihealth/svirlpool/commit/55c61df5e0e5f11838f9589582c53fc23c52f32b))
* migrate code from old repository ([#7](https://github.com/bihealth/svirlpool/issues/7)) ([2c68d5f](https://github.com/bihealth/svirlpool/commit/2c68d5f3889e93e1c2bdac0ecad789bb777d0141))
* support different hg38 flavours ([#29](https://github.com/bihealth/svirlpool/issues/29)) ([ee7f71b](https://github.com/bihealth/svirlpool/commit/ee7f71b0cdaabfb5dcd14914b841304d4a818848))


### Bug Fixes

* allowed mismatching chr names in mononucleotide filtering for re… ([#30](https://github.com/bihealth/svirlpool/issues/30)) ([3821344](https://github.com/bihealth/svirlpool/commit/3821344e822bf7692243e3a660a60e60e9667d52))
* HG30 sv calling feasible due to performance gains ([#28](https://github.com/bihealth/svirlpool/issues/28)) ([6d9ae6c](https://github.com/bihealth/svirlpool/commit/6d9ae6c1ee402c08b5f6da06fade8b5be93bfbcd))


### Documentation

* added-description-how-to-run-on-real-data ([#16](https://github.com/bihealth/svirlpool/issues/16)) ([f34ed06](https://github.com/bihealth/svirlpool/commit/f34ed06f39ae1c0242c50cb57acb55f2b55314d9))
* documenting vcf creation ([#9](https://github.com/bihealth/svirlpool/issues/9)) ([#10](https://github.com/bihealth/svirlpool/issues/10)) ([9335a4a](https://github.com/bihealth/svirlpool/commit/9335a4abb8f803c39459492a1e32b1f20193542e))
* illustration for README ([#2](https://github.com/bihealth/svirlpool/issues/2)) ([678a52a](https://github.com/bihealth/svirlpool/commit/678a52ac2ab2f94426dfe960ede5fdc780d0bee0))
* Update README with BioRXiv preprint link ([#18](https://github.com/bihealth/svirlpool/issues/18)) ([c261517](https://github.com/bihealth/svirlpool/commit/c2615172aa0cf609df2b12fac1cdb51de659b605))


### Continuous Integration

* add update-lockfile CI workflow ([#44](https://github.com/bihealth/svirlpool/issues/44)) ([ed35688](https://github.com/bihealth/svirlpool/commit/ed35688b8feae3b3a094c2d3f1f2f018ec744450))
