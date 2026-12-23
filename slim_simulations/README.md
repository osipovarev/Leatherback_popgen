# Leatherback genetic load: SLiM simulations (v2)

Two linked models share one genetic architecture (`genetics.eidos`) and one parameter file
(`params.sh`):

| Model | Mode | Question | Owner |
|---|---|---|---|
| `purging_two_pop.slim` | WF, generations | Reviewer: is the lower share of homozygous HIGH SNPs in small-stable populations purging or drift? | Katya |
| `projection_nonWF.slim` | nonWF, years, ages | Resilience: do purged (small-stable) or unpurged (large-declining) histories recover better once threats are reduced? | collaborator (starter only) |

The history model writes a checkpoint of each population just before the recent decline;
the projection model starts from it. Running both on identical genetics keeps the two
analyses consistent.

## What changed from v1

* **Demography from GONE.** small_stable = Eastern Pacific, large_declining = Western Pacific.
  The Ne trajectories are read from CSV files. The recent WP census decline is added on top,
  because it is too recent for GONE to detect.
* **Impact classes like snpEff.** Mutations are labelled LOW (synonymous-like),
  MODERATE (missense-like) and HIGH (LoF-like), each with its own fitness-effect distribution.
  This replaces v1's grouping by s alone.
* **Outputs match the manuscript figure:** number and fraction of homozygous SNPs by impact
  (panel C), fraction of SNPs by impact (panel A) and Rx/y (panel B), compared with your
  observed values.
* **Real sample sizes** (EP 41, WP 58), with `Q = 1`.
* **Checkpoints:** a burn-in file that can be reloaded, and pre-decline VCFs for the projections.
* **A nonWF projection starter** for the forward simulations.

## 1. The test, in one paragraph

The same history is run under four models. In `neutral`, HIGH/MODERATE labels are kept but
nothing has a fitness effect (pure drift: the reviewer's alternative). In `additive` (h = 0.5)
there is selection, but recessives get no extra exposure. In `recessive` (h–s relationship,
Robinson et al. 2022) purging can happen. `hsalt` is a milder h–s relationship, run as a
sensitivity check. Under drift alone, the HIGH share of an individual's homozygous SNPs is
the same in both populations, because drift doesn't distinguish impact classes. Your data
show it is about 5 % lower in the small-stable EP group, while the LOW share is higher.
If the `recessive` runs reproduce this and the `neutral` runs don't, drift alone can't
explain the pattern. `fig2_model_test.png` shows exactly this comparison.

## 2. Files

```
params.sh                 all parameters (edit this)
genetics.eidos            mutation types, DFEs, dominance, genome (shared by both models)
purging_two_pop.slim      history + genetic-load statistics (WF)
projection_nonWF.slim     forward projections starter (nonWF)
make_jobs.sh              job tables for SLURM arrays
run_history.sbatch        Nemo array job, history runs
run_projection.sbatch     Nemo array job, projections
summarise_sims.py         tables + figures for the history runs
observed_values_APPROX.csv  observed values read by eye from the figure -> replace
demography/
  EP_small_stable_APPROX.csv     GONE trajectories read by eye from panel C -> replace
  WP_large_declining_APPROX.csv
  gone_to_csv.py                 converts GONE output files to the CSV format
```

## 3. Parameters

### 3.1 Demography

**GONE trajectories.** `DEMOG_SMALL` / `DEMOG_LARGE` are CSVs with either
`years_ago,Ne` (converted using `GEN_TIME`) or `gen_ago,Ne` (used as is). The `_APPROX`
files were read by eye from the figure. Replace them with the real GONE output:

```bash
python demography/gone_to_csv.py Output_Ne_EP > demography/EP_small_stable_GONE.csv
python demography/gone_to_csv.py Output_Ne_WP > demography/WP_large_declining_GONE.csv
```

Ne is interpolated log-linearly between rows.

| Parameter | Meaning | Source |
|---|---|---|
| `GEN_TIME` | years per generation | **must equal the value used for GONE's years axis** |
| `N_ANC` | Ne of the ancestral Pacific population (burn-in) | heterozygosity (θ = 4Neμ) or PSMC; GONE doesn't reach this far back |
| `T_SPLIT` | generations since EP and WP diverged | literature / SMC++ / ∂a∂i. Must be longer than the GONE window |
| `N_SMALL_PRE`, `N_LARGE_PRE` | Ne between the split and the start of GONE | default −1 = oldest GONE value. GONE's oldest estimates are its least reliable, so vary these |
| `T_DECL_YEARS`, `DECL_FRAC_LARGE` | length and size of the recent WP decline | JAGS trends: abundance now / abundance at the start of the decline |
| `DECL_FRAC_SMALL` | the same for EP | 1 = no decline. **If EP nesting also declined in recent decades, set this from JAGS too**: GONE's flat EP Ne doesn't rule out a recent census drop |

How the history runs: burn-in at `N_ANC` for `BURN_MULT × N_ANC` generations → split → each
population at its pre-GONE size → GONE trajectory → (WP) decline → sample 41 EP and 58 WP
individuals.

### 3.2 Genetics (`genetics.eidos`)

| Type | Impact | Fitness effects |
|---|---|---|
| m1 | LOW | neutral |
| m2–m5 | MODERATE | gamma DFE `DFE_MEAN`, `DFE_SHAPE` (human, Kim et al. 2017), split into 4 s bins |
| m6–m9 | HIGH | gamma DFE `HIGH_DFE_MEAN`, `HIGH_DFE_SHAPE` (Kardos et al. 2021: mean −0.05, shape 0.5), same 4 bins |
| m10 | HIGH | recessive lethal, a share `P_HIGH_LETHAL` of HIGH mutations |

Nonsynonymous : synonymous new mutations = 2.31 : 1. A share `P_HIGH` of the nonsynonymous
mutations are HIGH. Dominance follows the s bin:

| Model | weak, moderate, strong, very strong (lethal) |
|---|---|
| recessive | 0.4, 0.1, 0.01, 0.0 (0.0) |
| hsalt | 0.5, 0.25, 0.05, 0.01 (0.0) |
| additive, neutral | 0.5 throughout |

**Calibrating `P_HIGH`.** Choose `P_HIGH` so that the simulated **large_declining** population
matches the observed WP HIGH share of SNPs and of homozygous SNPs under the `recessive`
model. Then use the same value in every model. This sets how much HIGH variation there is,
not the small-vs-large contrast that is being tested. If no plausible `P_HIGH` matches, a
weaker HIGH DFE fits the data better: many annotated LoF variants are probably benign. Try a
smaller `HIGH_DFE_MEAN` and report it.

**Genome size.** `N_GENES × GENE_LEN` is smaller than the real exome, so absolute **numbers**
of homozygous SNPs are smaller than in the data. **Fractions** compare directly. To compare
numbers, multiply simulated counts by (real CDS length / `N_GENES × GENE_LEN`), or simulate
the full gene count.

**`MU`** is a placeholder. Check it with the calibration below.

### 3.3 Calibration check

Simulated LOW heterozygosity per site, `n_snps_LOW − n_hom_LOW` divided by
`N_GENES × GENE_LEN / 3.31`, should be close to the observed synonymous heterozygosity in
EP and WP. If it isn't, adjust `N_ANC` (and/or `MU`).

## 4. Running on Nemo

```bash
conda create -n slim -c conda-forge slim      # SLiM >= 5; tested with 6.0.1
# quick local test (about a minute):
slim -d "OUTDIR='test'" -d N_GENES=300 -d N_ANC=1000 -d BURN_MULT=2 -d T_SPLIT=300 purging_two_pop.slim

bash make_jobs.sh                       # prints: sbatch --array=1-150 run_history.sbatch
sbatch --array=1-150 run_history.sbatch
python summarise_sims.py results --out summary --observed observed_values_APPROX.csv
```

Runtime with the defaults (5,000 genes, N_ANC 3,000, 30,000-generation burn-in) is roughly
15–30 min per replicate on one core. `neutral` is the slowest.

**Rerunning the post-split history without repeating the burn-in** (for sensitivity runs on
`T_SPLIT`, pre-GONE sizes, decline): add
`-d "LOAD_BURNIN='results/recessive_rep1_burnin.bin'"` with the same `MODEL`, `N_ANC`,
`BURN_MULT` and genetics. Replicates in the main analysis should each have their own burn-in.

## 5. Outputs and statistics

Per replicate (`results/<model>_rep<N>_*`): `_inds.csv` (het/hom counts per mutation type
for each sampled individual), `_sites.csv` (allele counts per site in each sample),
`_timecourse.csv`, `_params.txt`, and checkpoints `_burnin.bin` and
`_predecline_<pop>.vcf`.

`summarise_sims.py` computes, per individual and impact (LOW / MODERATE / HIGH):

| Statistic | Definition | Figure panel |
|---|---|---|
| `n_hom` | homozygous genotypes | number of homozygous SNPs |
| `frac_hom` | `n_hom` of this impact / `n_hom` summed over the three impacts | C |
| `n_snps`, `frac_snps` | het + hom genotypes, and their share | A (see note) |
| `Rx/y` | Σ fX(1−fY) / Σ fY(1−fX); X = small_stable, Y = large_declining | B |

Compute the observed values **with the same definitions**, then put them in
`observed_values.csv`. The `_APPROX` file has values read by eye from the figure.
Note: in panel A the three impact fractions add up to more than 1, so the manuscript uses a
different denominator than `frac_snps` here (perhaps MODIFIER variants, or variants counted
once per transcript). Either change the definition in `per_individual()` to match, or leave
panel A out of the comparison. Panels B and C match as written.

Figures:
* `fig1_frac_hom_by_impact.png`: like panel C, one row per model; black bars = observed.
* `fig2_model_test.png`: **the main result**. Small/large ratio of `frac_hom` and Rx/y per
  model, with the observed value in red.
* `fig3_n_hom_by_impact.png`: numbers of homozygous SNPs (see the genome-size note).
* `fig4_timecourse.png`: HIGH share of homozygous SNPs through time in both populations.

## 6. Forward projections (with the collaborator)

**WF or nonWF?** Both, for different questions. The reviewer question concerns allele
frequencies and homozygosity. WF in Ne units is standard for that (Kyriazis et al. 2021) and
is fed directly by GONE Ne. Projections of numbers, recovery and extinction need the nonWF
model: ages, maturity, survival, remigration. The two are joined by the pre-decline
checkpoint:

```
WF history (Ne from GONE) --> <model>_rep<N>_predecline_<pop>.vcf --> nonWF projection (years)
```

The VCF carries every segregating mutation with its type and s. The binary burn-in file
can't be loaded into a nonWF model because it has no ages, so VCF is the handoff format.

`projection_nonWF.slim` is a **working starter**. It loads the checkpoint, assigns ages
from the survival schedule, grows to K over `COND_YEARS`, applies `THREAT_MORT` for
`THREAT_YEARS` (the observed decline), then reduces mortality by `MITIGATION` for
`PROJ_YEARS`. It logs N, adults, nesting females, relative genetic fitness and homozygous
HIGH load per year. Every life-history value is a **PLACEHOLDER** for the collaborator's
values. Run with `bash make_jobs.sh projection` and `run_projection.sbatch`. The `neutral`
model's checkpoints give the "no harmful mutations" control.

**Things to agree on before production runs:**

1. **Ne vs census.** The checkpoint holds Ne-many individuals (e.g. WP ≈ 3,000). The
   projection sets `K = N / NE_K_RATIO`, where `NE_K_RATIO` is Ne/N *of the nonWF life
   history*. To estimate it, run the projection with `MODEL=neutral`, no threat, and compare
   heterozygosity change with the census size (as in Robinson et al. 2022, where Ne/K was
   0.54). The alternative is running the whole history in nonWF. That is slower, because K
   is then census-sized and the burn-in takes days, but it is internally consistent. The
   checkpoints allow either route.
2. **Genetic load is applied every year.** Two settings follow Robinson et al. 2022, and
   both are switches:
   * `S_PER_YEAR=T`: weak and moderate effects (s ≥ −0.01) are divided by `GEN_TIME`.
     Strongly deleterious and lethal effects act once.
   * `NORMALIZE_FITNESS=T`: survival is relative to the population's mean genetic fitness
     at the start. The empirical survival rates already include today's load, so only
     *changes* in load (inbreeding as the population shrinks, or purging) alter survival.
     Without this, placeholder life histories crash even with no threat.
3. **Threat calibration.** Tune `THREAT_MORT` (and `THREAT_MIN_AGE`) until the simulated
   decline over `THREAT_YEARS` matches the JAGS trend for that population. Do this
   separately for EP and WP. Calibrate with the `recessive` checkpoint and reuse the value
   for `neutral`, so the genetic comparison isn't confounded.
4. **Recruitment.** `RECRUITS_PER_BREEDER` is age-1 recruits per nesting female, which
   collapses clutches × clutch size × hatching success × egg-to-age-1 survival into one
   number. `REMIG_INTERVAL` sets the breeding probability (1/interval per year).
   `MAX_AGE` caps lifespan.
5. **Shared genetics.** Pass the same genetics to both models. `params.sh` does this via
   `genetics_args`. Keep `Q = 1` in the history runs that produce checkpoints.

## 7. Notes

* Mutations fixed in one population but not the other stay in the outputs (counted as
  homozygous there). Mutations fixed everywhere become substitutions and drop out. They
  wouldn't be called against the reference either.
* In VCFs written by SLiM, `MT` = mutation type (1–10, see 3.2). `EFF` (SLiM 6) or `S`
  (SLiM 5) = s.
* References: Robinson et al. 2022 *Science* (vaquita; h–s, gene layout, nonWF design);
  Kyriazis et al. 2021 *Evol Lett*; Kim et al. 2017 *Genetics*; Kardos et al. 2021 *PNAS*;
  Do et al. 2015 *Nat Genet* (Rx/y).
