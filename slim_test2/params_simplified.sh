# params_simplified.sh -- ALL parameters for the simplified purging-vs-drift simulations
# (purging_simplified.slim). Self-contained: does not read params.sh.
#
# Design: one ancestral population splits into two populations that differ ONLY in size
# afterwards: large stays at N_LARGE, small drops to N_SMALL. No trajectories, no declines.
#
# Run:
#   PARAMS=params_simplified.sh bash make_jobs.sh        # prints the sbatch command
#   sbatch --export=ALL,PARAMS=params_simplified.sh --array=1-<N> run_simplified.sbatch
#   python summarise_sims.py results_simplified --out summary_simplified
#
# Units: generations, per-generation rates, diploid Ne. TODO = still needs a turtle value.

JOB_SCRIPT=run_simplified.sbatch        # make_jobs.sh prints the submit command for this script

# ============================================================ RUN CONTROL
OUTDIR=results_simplified
MODELS="neutral additive recessive"     # add hsalt for a dominance sensitivity run
NREPS=50                                # replicates per model (100 if you want p < 0.01)

# ============================================================ DEMOGRAPHY
N_SMALL=500                             # Ne of the small population after the split (EP-scale, GONE)
N_LARGE=3000                            # Ne of the large population (WP-scale, GONE)
N_ANC=3000                              # ancestral Ne; keep equal to N_LARGE
BURN_MULT=10                            # burn-in = BURN_MULT x N_ANC generations (30,000)

T_SPLIT=2000                            # generations since the small population became small (PSMC)
T_SPLITS=""                             # empty for the main runs (output in OUTDIR);
                                        # robustness check e.g. "1000 4000"
                                        # (each value then gets its own subfolder OUTDIR/T<value>)

# ============================================================ SAMPLING
N_SAMPLE_SMALL=41                       # same sizes as the real data
N_SAMPLE_LARGE=58

# ============================================================ GENETICS
# keep identical to params.sh if the projections should use the same genetics
N_GENES=5000                            # simulated genes
GENE_LEN=1760                           # TODO: mean CDS length per gene (leatherback annotation)
MU=1e-8                                 # TODO: per-site per-generation mutation rate (same as PSMC)
R_BETWEEN=1e-3                          # recombination between adjacent genes; none within genes
DEL_NEUTRAL_RATIO=2.31                  # new nonsynonymous : synonymous mutations

# MODERATE (missense): gamma distribution of selection coefficients (sign flipped in the script)
DFE_MEAN=0.01314833                     # human, Kim et al. 2017
DFE_SHAPE=0.186

# HIGH (LoF): calibrated to the Western Pacific HIGH homozygote share (~0.022)
P_HIGH=0.05                             # share of nonsynonymous mutations that are HIGH
HIGH_DFE_MEAN=0.01314833                # same distribution as missense ...
HIGH_DFE_SHAPE=0.186
P_HIGH_LETHAL=0.1                       # ... plus 10% recessive lethals (sensitivity: 0.05, 0.2)
P_HIGH_NEUTRAL=0.0                      # share of HIGH mutations with no fitness effect (mixture model; 0 = off)

# -d arguments for the genetics (used by run_simplified.sbatch)
genetics_args() {
  echo -d N_GENES=$N_GENES -d GENE_LEN=$GENE_LEN -d MU=$MU -d R_BETWEEN=$R_BETWEEN \
       -d DEL_NEUTRAL_RATIO=$DEL_NEUTRAL_RATIO \
       -d DFE_MEAN=$DFE_MEAN -d DFE_SHAPE=$DFE_SHAPE -d P_HIGH=$P_HIGH \
       -d HIGH_DFE_MEAN=$HIGH_DFE_MEAN -d HIGH_DFE_SHAPE=$HIGH_DFE_SHAPE \
       -d P_HIGH_LETHAL=$P_HIGH_LETHAL -d P_HIGH_NEUTRAL=${P_HIGH_NEUTRAL:-0.0}
}
