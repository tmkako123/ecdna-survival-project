# References and resource scope

Checked 2026-11-03. Data used for modeling are frozen local copies, not automatically updated downloads.

| Resource | Study / source | Role in this extension |
|---|---|---|
| COSMIC Cancer Gene Census v104 GRCh37 | [Sondka et al., 2018](https://www.nature.com/articles/s41568-018-0060-1); [COSMIC](https://cancer.sanger.ac.uk/cosmic) | Defines an external set of cancer genes; the exact downloaded v104 file, not the paper's historical gene count, determines the modeled set |
| FANTOM5 permissive hg19 atlas | [Andersson et al., 2014](https://www.nature.com/articles/nature12787); [FANTOM5](https://fantom.gsc.riken.go.jp/5/) | Defines potential enhancer locations across tissues, not activity in each PCAWG tumor |
| Random survival forests | [Ishwaran et al., 2008](https://doi.org/10.1214/08-AOAS169) | Nonlinear prediction with right-censored survival outcomes |
| ecDNA regulatory cooperation | [Hung et al., 2021](https://www.nature.com/articles/s41586-021-04116-8) | Biological motivation for distinguishing cargo/regulation from maximum copy number |
| ecDNA segregation | [Cis and trans regulatory mechanisms, 2026](https://www.nature.com/articles/s41556-026-01982-0) | Motivation for regulatory architecture; our atlas overlaps do not measure the functional H3K27ac/tethering mechanism |
| Selection bias | [Cawley and Talbot, 2010](https://www.jmlr.org/beta/papers/v11/cawley10a.html) | Reason to select hyperparameters and model family within inner CV |
| Censored concordance | [Uno et al., 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3079915/) | IPCW concordance and the importance of specifying censoring assumptions and time support |
| Prediction error | [Graf et al., 1999](https://pubmed.ncbi.nlm.nih.gov/10474158/) | Censoring-adjusted evaluation of survival-probability predictions |
| Software settings | [randomForestSRC reference](https://www.randomforestsrc.org/reference/tune.rfsrc.html) | Meaning of forest tuning parameters; exact installed version is recorded per run |

COSMIC data may have redistribution restrictions. Retain this local research package for the authorized project; check resource terms before posting raw source files publicly. No credentials, private account data or access tokens are included.
