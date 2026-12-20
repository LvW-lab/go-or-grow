## Canonical gene sets for the go-or-grow project.
## Auto-extracted from 01_ivygap_gogrow.R on 2026-08-08.
## Both the Ivy GAP and Darmanis arms should source THIS file,
## so the two arms can never drift apart. Edit here, not there.

GENE_SETS <- list(PROLIF = c("MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "BIRC5", 
"ZWINT", "UBE2C", "RRM2", "TYMS", "PCNA", "AURKA", "AURKB", "CENPF", 
"ASPM", "NUSAP1", "TPX2", "PLK1", "CDC20", "KIF20A", "TK1", "MCM2", 
"GINS2", "PTTG1"), G2M = c("CCNB1", "CCNB2", "CDK1", "PLK1", 
"AURKA", "AURKB", "BUB1", "CDC20", "KIF20A", "TPX2", "TOP2A", 
"UBE2C", "CENPF", "NUSAP1"), HYPOXIA = c("VEGFA", "ADM", "NDRG1", 
"CA9", "SLC2A1", "HILPDA", "BNIP3", "PGK1", "LDHA", "ANGPTL4", 
"EGLN3", "P4HA1", "DDIT3", "ALDOA", "ENO1"), NEURONAL = c("SNAP25", 
"SYT1", "RBFOX3", "NEFL", "NEFM", "SYN1", "STMN2", "MAP2", "CAMK2A", 
"GRIN1", "GRIN2B", "GABRA1", "SLC17A7", "NRGN", "THY1"), OLIGO = c("MBP", 
"PLP1", "MOG", "MAG", "CNP", "MOBP", "CLDN11", "TF", "ERMN"), 
    TUMOUR = c("SOX2", "OLIG2", "PTPRZ1", "BCAN", "FABP7", "CD44", 
    "CHI3L1", "EGFR", "NES", "POU3F2", "SALL2", "GFAP", "VIM"
    ), INVASION = c("CD44", "ITGB1", "ITGA5", "FN1", "TNC", "MMP2", 
    "MMP14", "TIMP1", "SPARC", "SERPINE1", "PLAU", "PLAUR", "CTGF", 
    "THBS1", "LGALS1"))
