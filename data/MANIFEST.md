# Data manifest

Made by `src/01a_manifest.py`. Do not edit by hand.

The raw files are not part of this repository. To repeat the analysis,
download them from the sources below and compare the SHA-256 checksums
(command: `sha256sum filename`).

The date is the file's own timestamp, which is the time the download finished.

| File | Source | Note | Date | Size (bytes) | SHA-256 |
|-|-|-|-|-|-|
| `5231_79_PCSK9_PCSK9.txt.gz` | https://download.decode.is/form/folder/proteomics | folder page, linked as "list" under "Ferkingstad, E. et al." on https://www.decode.com/summarydata/ | 2026-11-13 | 953,852,898 | `f4ecdff9db7b9aff4b374213a9b31301321915beb821ced4a216c261719b1dbe` |
| `assocvariants.annotated.txt.gz` | https://download.decode.is/form/2021/assocvariants.annotated.txt.gz | direct link | 2026-11-13 | 441,697,192 | `c5d5f9a73b5ce20e4a2faa9e00cab5d9a86cc94e6db20ac098ba6310f7c45e38` |
| `assocvariants.excluded.txt.gz` | https://download.decode.is/form/2021/assocvariants.excluded.txt.gz | direct link | 2026-11-16 | 53,551,092 | `b0d42ba122a9c570343a03cc6179f705f45fac61a6bc16aa0943f24da14d951d` |
| `proteomics_readme.txt` | https://download.decode.is/form/2021/proteomics_readme.txt | direct link | 2026-11-13 | 1,966 | `78928fd0686a062550519be8aa0145e4ed89e9a3dddb26952f906e66a8a754c4` |
| `41588_2021_978_MOESM4_ESM.xlsx` | https://link.springer.com/10.1038/s41588-021-00978-w | paper page, section "Supplementary information", Supplementary Tables | 2026-11-13 | 44,366,108 | `e3f907a11b452f979db8241ed852c1542d00ed5373c39b53c6a79702f8b80ef6` |
| `LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz` | https://csg.sph.umich.edu/willer/public/glgc-lipids2021/ | results page, folder results/ancestry_specific | 2026-11-13 | 2,288,565,715 | `36b8d68476a00fcd5a599abe5877bcab3290becd55c3ef64e0dccf9b7c6f65ab` |
| `README(GLGC).txt` | https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/ancestry_specific/README | direct link, saved under a different file name | 2026-11-13 | 1,056 | `2b97fc3647c857f84190aa41e18599e6614ec056f1fcc9fd2f54b75733803427` |
| `GCST90132314_buildGRCh37.tsv` | https://www.ebi.ac.uk/gwas/ | GWAS Catalog, study GCST90132314 | 2026-11-13 | 3,250,443,774 | `90d3ef0a4a3783e374e35ae341383cf3df96b114d236299c366eb50c08695e97` |
| `READMEEU.txt` | https://www.ebi.ac.uk/gwas/ | GWAS Catalog, study GCST90132314, readme, saved under a different file name | 2026-11-13 | 4,427 | `2d8b59bc1aa2b4da836b03ed1bddf15bf8c43955febdefd476891a6d82975202` |
| `md5sum.txt` | https://www.ebi.ac.uk/gwas/ | GWAS Catalog, study GCST90132314, official MD5 checksums | 2026-11-13 | 134 | `9bb702d74cb357160b27bd3dd8fc878acbdf6bc42254d0e8eb12cf83501f905e` |

## Check against the official checksums of the CAD study

- `GCST90132314_buildGRCh37.tsv-meta.yaml`: file was not downloaded (not needed for the analysis)
- `GCST90132314_buildGRCh37.tsv`: MD5 `92bc58de063ebbf34c4ee39adbdaf798` equals the official value: PASS
