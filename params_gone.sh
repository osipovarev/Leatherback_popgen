# params_gone.sh -- ALL parameters for the GONE-based purging-vs-drift runs
# (purging_two_pop.slim). Self-contained: does not read params.sh.
#
# Design: ancestral population (N_ANC) -> split 10,000 years ago into
#   small_stable    = Eastern Pacific, Ne from GONE
#   large_declining = Western Pacific, Ne from GONE, plus the recent census decline
# Between the split and the start of the GONE window (~5,000 years ago) each population
# stays at its oldest GONE value.
#
# Run:
#   PARAMS=params_gone.sh bash make_jobs.sh              # prints the sbatch command
#   sbatch --export=ALL,PARAMS=params_gone.sh --array=1-<N> run_history.sbatch
#
# Units: generations, per-generation rates, diploid Ne, unless marked years.
# TODO = still needs a turtle value.

JOB_SCRIPT=run_history.sbatch

# ============================================================ RUN CONTROL
OUTDIR=results_gone_10k
MODELS="neutral additive recessive"
NREPS=50
Q=1                                     # no scaling

# ============================================================ DEMOGRAPHY
GEN_TIME=30                             # years per generation (same as for GONE and PSMC)
DEMOG_SMALL=demography/EP_small_stable_APPROX.csv      # replace with the real GONE output
DEMOG_LARGE=demography/WP_large_declining_APPROX.csv

T_SPLIT=333                             # 10,000 years (end of PSMC) / GEN_TIME = 333 generations
T_SPLITS=""                             # leave empty (single split time)

N_ANC=3000                              # TODO: ancestral Ne before the split (PSMC at 10,000 years)
BURN_MULT=10                            # burn-in = 10 x N_ANC generations
N_SMALL_PRE=-1                          # Ne between the split and the GONE window (-1 = oldest GONE value)
N_LARGE_PRE=-1

T_DECL_YEARS=40                         # recent WP census decline (JAGS)
DECL_FRAC_LARGE=0.12                    # -5.2%/yr over 40 years: 0.948^40 = 0.12 (1.0 = leave the decline out)
DECL_FRAC_SMALL=1.0                     # EP: no decline

# ============================================================ SAMPLING
N_SAMPLE_SMALL=41
N_SAMPLE_LARGE=58

# ============================================================ GENETICS (mixture model)
N_GENES=5000
GENE_LEN=1760                           # TODO: mean CDS length per gene (leatherback annotation)
MU=1e-8                                 # TODO: per-site per-generation mutation rate (same as PSMC)
R_BETWEEN=1e-3
DEL_NEUTRAL_RATIO=2.31

DFE_MEAN=0.01314833                     # MODERATE (missense): human, Kim et al. 2017
DFE_SHAPE=0.186

P_HIGH=0.05                             # share of nonsynonymous mutations that are HIGH
HIGH_DFE_MEAN=0.05                      # harmful part of HIGH: strongly deleterious (Kardos et al. 2021)
HIGH_DFE_SHAPE=0.5
P_HIGH_LETHAL=0.1                       # share of HIGH that are recessive lethals
P_HIGH_NEUTRAL=0.3                      # share of HIGH with no effect: use your calibrated value

# ============================================================ CHECKPOINTS
SAVE_CHECKPOINTS=F                      # not needed for the purging question
SAVE_TREES=F

# -d arguments for the genetics (used by run_history.sbatch)
genetics_args() {
  echo -d N_GENES=$N_GENES -d GENE_LEN=$GENE_LEN -d MU=$MU -d R_BETWEEN=$R_BETWEEN \
       -d DEL_NEUTRAL_RATIO=$DEL_NEUTRAL_RATIO \
       -d DFE_MEAN=$DFE_MEAN -d DFE_SHAPE=$DFE_SHAPE -d P_HIGH=$P_HIGH \
       -d HIGH_DFE_MEAN=$HIGH_DFE_MEAN -d HIGH_DFE_SHAPE=$HIGH_DFE_SHAPE \
       -d P_HIGH_LETHAL=$P_HIGH_LETHAL -d P_HIGH_NEUTRAL=$P_HIGH_NEUTRAL -d GEN_TIME=$GEN_TIME
}
