

OUTDIR=results

# ---------------------------------------------------------------- history runs
MODELS="neutral additive recessive"     # add hsalt for the dominance sensitivity run
NREPS=50
Q=1                                     # keep 1: EP is ~450 and sample sizes are 41/58

# demography
GEN_TIME=30                             # generation time (like in GONE)
DEMOG_SMALL=demography/EP_small_stable_APPROX.csv  # numerical replication of GONE simulations
DEMOG_LARGE=demography/WP_large_declining_APPROX.csv
N_ANC=5000                              # ancestral Pacific Ne - from PSMC: ~5000 (at 60kya)
BURN_MULT=10                        # burn-in = BURN_MULT * N_ANC generations (technical)
T_SPLIT=2000                            # generations since EP and WP split - estimate from PSMC: ~60kya
N_SMALL_PRE=-1                     # Ne before the GONE window (-1 = oldest GONE value)
N_LARGE_PRE=-1         # same
T_DECL_YEARS=40                  # years of the recent WP census decline? - matters for projections
DECL_FRAC_LARGE=0.2         # WP abundance now / before the decline - projections
DECL_FRAC_SMALL=1.0         # EP: 1 = no decline - projections
SAVE_CHECKPOINTS=T         # burn-in + pre-decline VCFs for projections

# ---------------------------------------------------------------- genetics (shared)
N_GENES=19000          # number of simulated genes
GENE_LEN=2370          # mean CDS length per gene from the derCor annotation
MU=1e-8                     # mutation rate for turtles - this is from other species so not sure
R_BETWEEN=1e-3       # recombination between adjacent genes

DFE_MEAN=0.01314833   # MODERATE (missense) DFE: human, Kim et al. 2017
DFE_SHAPE=0.186
P_HIGH=0.05           # hare of nonsynonymous mutations that are LoF-like
HIGH_DFE_MEAN=0.05    # HIGH (LoF) DFE: Kardos et al. 2021
HIGH_DFE_SHAPE=0.5
P_HIGH_LETHAL=0.1     # share of LoF-like mutations that are recessive lethal

# ---------------------------------------------------------------- projections
PROJ_POP=large_declining                # or small_stable
MITIGATIONS="0.0 0.5 0.9 1.0"
THREAT_MORT=0.05                        # TODO: tune to the JAGS trend (README 6)
THREAT_YEARS=40
PROJ_YEARS=100
# life history: PLACEHOLDERS in projection_nonWF.slim; override here once known, e.g.
# PROJ_EXTRA="-d AGE_MAT=16 -d S_ADULT=0.9 -d S_JUV=0.8 -d REMIG_INTERVAL=3 -d RECRUITS_PER_BREEDER=30 -d NE_K_RATIO=0.5"
PROJ_EXTRA=""

# -d arguments for the genetics, shared by both models
genetics_args() {
  echo -d N_GENES=$N_GENES -d GENE_LEN=$GENE_LEN -d MU=$MU -d R_BETWEEN=$R_BETWEEN \
       -d DFE_MEAN=$DFE_MEAN -d DFE_SHAPE=$DFE_SHAPE -d P_HIGH=$P_HIGH \
       -d HIGH_DFE_MEAN=$HIGH_DFE_MEAN -d HIGH_DFE_SHAPE=$HIGH_DFE_SHAPE \
       -d P_HIGH_LETHAL=$P_HIGH_LETHAL -d GEN_TIME=$GEN_TIME
}
