# Competitor and literature audit (Phase A)

Method: each repository (not ASE, which is described from its documentation and the installed 3.30 package) was cloned at its default branch on 2026-12-14 and the relevant modules were
read (file names below). Claims are about *that snapshot*. No code was copied: AGOX, GOCIA and GDPy are
GPL-3, ACAT is LGPL-3, `gg` is LGPL-2.1 (not compatible for copying), SCGO is MIT, Galoop carries no
license file. Only ideas are used, re-implemented from the papers.

| Package (snapshot) | Search | Moves | Uniqueness / dedup | Surrogate / learning | Notable for gg |
|---|---|---|---|---|---|
| **gg** (0.4.1) | single-walker GCBH, adaptive T | graph modifiers (Add/Remove/Replace/Swap/Rattle/Cluster*), weight x1.05 | WL fingerprint + exact VF2++ on bond graph, pre-relaxation filter | none | graph moves are the differentiator |
| **AGOX** (`agox/samplers`, `acquisitors`, `models`) | Metropolis, k-means, genetic, concurrent tempering (replica exchange) samplers | generators: random, rattle, add/remove, replace, permutation, symmetry-aware, complementary-energy | `minimum_dist`, kernel-similarity sampler | GPR / sparse GPR / ensemble on local descriptors (SOAP, fingerprint, voronoi, spectral-graph), LCB / EI acquisitors, relax candidates on the surrogate first | the model for candidate screening (Phase D); `ConcurrentTempering` for the replica-exchange question |
| **GOCIA** (`bh/`, `ga/`, `ensemble/comparator.py`) | grand-canonical BH and GA | fragments, rattle, grow, leach, permute, translate | sorted pair-distance comparator (`srtDist`, relative cumulative + max difference), energy gate, geometry gate | none | the sorted-distance idea is adopted here (re-implemented, species-resolved, MIC, O(N) storage) |
| **GDPy** (`exploration/basin_hopping`, `genetic_algorithm`, `monte_carlo`, `population`) | BH, GA, MC, SA, umbrella sampling | modifiers incl. cluster/periodic crossover | selection by energy / structure | MLIP training loops (active learning) | project-level workflows; not comparable at algorithm level |
| **ACAT** (`ga/`, `adsorption_sites.py`, `kernels/wl_kernel.py`) | ASE-GA operators for slabs/particles/adsorbates | Add/Remove/Move/Replace adsorbate, group substitute/permute, cut-and-splice crossovers (slab, particle, adsorbate) | `AdsorptionGraphComparator` (adsorbate-overlayer graph automorphism), `WLGraphComparator`, site comparators | WL kernel | adsorbate-site-aware graph comparison and crossover operators (Phase C) |
| **SCGO** (`algorithms/`, `minima_search/`) | BH and GA for clusters/slabs/TS (NEB) | rattle-like, GA mutations/crossover | database of minima (SQLite) | batched MLIP relaxation (TorchSim) | batched MLIP execution and database provenance (Phase D) |
| **Galoop** (`fingerprint.py`, `gpr.py`, `spawn.py`) | GCGA after GOCIA with a composition GPR | splice, merge, add, remove, displace, rattle-slab, translate | post-relaxation cascade: composition gate, energy gate, distance-histogram cosine, SOAP Tanimoto | GPR over **composition** with UCB (kappa decays, boosted on stall) | the cleanest published separation of pre- and post-relaxation filtering; UCB on composition, not on moves |
| **ASE** GA / minima hopping | GA (cut-and-splice), minima hopping (MD + quench, adaptive T and E_diff) | MD escape, mutations | `OFPComparator`, energy-based | none | minima hopping's two-feedback adaptation of T and acceptance is the standard heuristic for basin escape |

## What is transferable, what is not

* **Adaptive selection of *moves* is not done by any of them.** Searches of all six snapshots for
  `bandit|ucb|thompson|exp3` find UCB only in Galoop's composition GPR. In GOCIA/Galoop/ACAT/ASE-GA the
  mutation probabilities are fixed user rates; AGOX mixes generators by fixed probability. gg's existing
  x1.05 weight update is therefore already ahead of the field, and a bandit has to beat *it*.
* **Uniqueness**: three families exist: topological (ACAT, gg), sorted-distance / distance-histogram
  (GOCIA, Galoop pre-filter, AGOX `minimum_dist`), local-environment kernels (SOAP in Galoop, AGOX). Galoop shows the
  value of an explicit cheap-to-expensive cascade *after* relaxation. gg adds a geometry criterion that is
  benchmarked against labelled data rather than assumed (see `phase_a.md`).
* **Surrogates (AGOX)** need a descriptor of variable composition and an energy reference that is consistent
  across candidates; gg's grand potential needs the same care. This is Phase D and is not started.
* **Replica exchange (AGOX concurrent tempering)** changes the sampling claim: gg's adaptive-temperature
  walker is an optimizer, not an equilibrium sampler, and must stay documented as such.

## Opportunities for differentiation of gg
1. Graph moves with explicit chemistry (Add with site/coordination constraints, Remove by subgraph,
   Replace, cluster moves) shared by *every* search strategy through one policy interface.
2. Reward-based, *context-free* move selection first (this phase), site-conditioned selection next (Phase B).
3. Geometry-aware, tolerance-calibrated uniqueness with measured false-merge/false-split rates.
4. Grand-potential re-ranking of one archive over many reservoirs (Phase E); GOCIA/Galoop rerun per mu.

## Literature used (to be verified before citing in a paper)
Wales & Doye, JPCA 101, 5111 (1997) basin hopping; Goedecker, JCP 120, 9911 (2004) minima hopping;
Vilhelmsen & Hammer, JCP 141, 044711 (2014) and Jørgensen et al., JCP 151, 054111 (2019) / Christiansen et al.,
JCP 157, 054701 (2022) (AGOX, surrogate-assisted search); Zhang et al., JCTC (GOCIA); Jacobsen/Larsen
(ASE); Auer, Cesa-Bianchi, Fischer, Mach. Learn. 47, 235 (2002) UCB1; Garivier & Moulines, ALT 2011 (D-UCB);
Chapelle & Li, NIPS 2011 (Thompson sampling); Auer et al., SIAM J. Comput. 32, 48 (2002) EXP3;
Oganov & Valle, JCP 130, 104504 (2009) (fingerprint-based structure comparison; sorted-distance relatives).
Page numbers are from memory and must be checked before they appear in a manuscript.
