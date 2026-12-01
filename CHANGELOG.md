# Changelog

## [4.7.0](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.6.0...v4.7.0) (2026-12-01)


### Features

* add install_ont.sh to manage versioned conda envs ([#300](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/300)) ([7876b53](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/7876b533ec4cc465a88e6cf5f534a73e425b0319))
* **email:** show project number and bare genome build in QC table ([#296](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/296)) ([1b3a990](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/1b3a99098058ac02c7b983dbaaf5924c8acba0a8))


### Documentation

* add AGENTS.md ([#299](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/299)) ([efd4d4c](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/efd4d4cadbf47045eea844fd6fee7cd44c1d3383))

## [4.6.0](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.5.3...v4.6.0) (2026-11-17)


### Features

* added RB barcode logic ([#294](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/294)) ([9e1fa37](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/9e1fa37a92b3577f841150f456a340ec30f33172))

## [4.5.3](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.5.2...v4.5.3) (2026-10-01)


### Bug Fixes

* double slash in parkour api urls ([eec1e5f](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/eec1e5ff210923e9a27ea305ae964787e78f7fb1))
* pod5 file structure changed due to specific format required for plasmid workflow ([eec1e5f](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/eec1e5ff210923e9a27ea305ae964787e78f7fb1))

## [4.5.2](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.5.1...v4.5.2) (2026-07-02)


### Bug Fixes

* counting skip pods to match the number in final_transfer ([#288](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/288)) ([37dd849](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/37dd84927e8642b078c72beae32a0e998b2fc0c0))

## [4.5.1](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.5.0...v4.5.1) (2026-05-28)


### Bug Fixes

* using glob to detect pod5 files in target dir ([#285](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/285)) ([5935979](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/5935979e3a79ec5690eac1ffd0db789016229587))

## [4.5.0](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.4.0...v4.5.0) (2025-11-04)


### Features

* pod5 file number verification [#280](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/280) ([0fb16f1](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/0fb16f1db494e85920f717e760f05365348e228a))


### Bug Fixes

* Ignore reference organism upon alignment during basecalling (if 16s ont data) [#278](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/278) ([0fb16f1](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/0fb16f1db494e85920f717e760f05365348e228a))
* Pod5 check and 16s ONT data processing  ([#281](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/281)) ([0fb16f1](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/0fb16f1db494e85920f717e760f05365348e228a))
* pycoQC: No bam consideration if 16s ONT data. ([0fb16f1](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/0fb16f1db494e85920f717e760f05365348e228a))

## [4.4.0](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.3.2...v4.4.0) (2025-09-25)


### Features

* enable spliced mapping for cdna and rna protocols ([#275](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/275)) ([23abab0](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/23abab013e1f4001abbd571b2c10addd7cccf5ab))

## [4.3.2](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.3.1...v4.3.2) (2025-09-05)


### Bug Fixes

* email reporting number consistency ([#270](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/270)) ([c368a17](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/c368a17183f2f896437f2353b85b5e26a7c39bc6))

## [4.3.1](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.3.0...v4.3.1) (2025-09-04)


### Bug Fixes

* relax wildcard constraint to include dashes in filenames. ([#268](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/268)) ([141c9b8](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/141c9b823c3b99b0feccd8f6a3096f286c6f70a3))

## [4.3.0](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.2.1...v4.3.0) (2025-08-14)


### Features

* implement GPU check ([#265](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/265)) ([97b7ef3](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/97b7ef34f49960afcf9d41d1bcf876a2f75852bc))

## [4.2.1](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.2.0...v4.2.1) (2025-08-14)


### Bug Fixes

* porechop input for mqc, mqc output expand on project set ([#263](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/263)) ([9962bfb](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/9962bfbdb7a8893bd555d21396316a5d1f3682a0))

## [4.2.0](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/compare/v4.1.0...v4.2.0) (2025-08-13)


### Features

* include elapsed time in config ([#261](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/issues/261)) ([b275480](https://github.com/maxplanck-ie/nanoporeReads_dataTransfer/commit/b2754804fe353d7eaf4fcc3bb63231d3f9302a15))
