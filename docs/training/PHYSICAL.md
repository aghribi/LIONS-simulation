# A physical game: LIONS verdict, reduced model, surrogate (registered 2026-11-02, before running)

No CIME map is in hand, so everything here runs on a synthetic map, labelled as such in the game. Results show self-consistency of the game's cyclotron physics. They say nothing about a real machine.

## One model slot

A pass is `run(machine, ion, knobs, errors, draws) -> Beam` (`lions.game.machine.run`, tier T0). The reduced model and the surrogate return the same `Beam` from the same arguments, so they plug in at the two call sites, `Mission.refresh` and `behind.py`. LIONS is too slow for this slot: it runs in the background on a settled tune and reports a verdict.

Downstream of extraction (deflector, steerers, quadrupole, degrader, target) stays closed forms in every model.

## Machine: F18

Radius 0.45 m, 4 sectors, flutter 0.1, no spiral, 2 dees of 30 deg, protons, harmonic 2, 18 MeV (`scenarios/missions.yaml`). LIONS interpolation: Hermite.

LIONS has no space charge (`docs/guide/01_overview.md`). The T0 space charge term has no LIONS counterpart, so `source_ua` only scales current in the LIONS verdict. This is reported beside each verdict.

## Stage A: LIONS judges the tune

**Question.** How often do T0 and LIONS agree on a tune T0 calls in spec?

**Gates on the synthetic machine, before any verdict.**
- Map: at the design setting, cumulative RF phase slip below 20 deg up to extraction, with no energy gain beyond the deck's. Qr and Qz real from injection to extraction.
- Dees: energy gain per turn within 5% of T0's `energy_gain` at the same voltage and phase.

**Gate results and amendment, 2026-11-02, before any verdict.** `benchmarks/case_p.py`, single deterministic tracks, centred particle.
- Map: passed. Largest phase slip 9.44 deg, Qr and Qz real at 30 energies from 0.03 to 18.54 MeV.
- Dees: gain within 5% at 0.091 MeV and above (0.989 to 1.020), failed at 0.03 MeV (0.510). A 30 keV proton cannot lose what T0's cosine formula asks, and the crest gain matches.
- Amendment: verdict runs start at 0.091 MeV. Below it lies the invented central region, so LIONS does not judge the first turns.
- Added gate, before the verdicts: off-axis particles, since the constant flutter at small radius is unphysical near the centre. From 0.091 MeV at the crest, z0 = 3 mm (T0's `z_injection`) and 6 mm. Passes if the proton reaches 18 MeV, |z| at the theta = 0 section stays below the 15 mm of `z_aperture`, and phase slip stays below 20 deg.

**Off-axis gate result, CRIANN job 3316753 at 684ffdc.** Passed. Same setting and phase, single deterministic tracks, z at the theta = 0 section only:

| z0 | Final energy | Largest z | Largest phase slip |
|---|---|---|---|
| 0 mm | 18.040 MeV | 0 mm | 5.06 deg |
| 3 mm | 18.042 MeV | 3.35 mm | 4.97 deg |
| 6 mm | 18.050 MeV | 6.92 mm | 4.96 deg |

The rerun on CRIANN reproduces the laptop's map and dee gate numbers as printed (9.44 deg, gain ratios 0.510 and 0.989 to 1.020). Particles off the design radius or momentum remain untested.

**Test set.** The tunes in spec from `benchmarks/runs/case_t_drift`, F18: 20 conditions for PPO seed 0, and those Nelder-Mead reached. The tunes must be regenerated from the pinned code, since the Parquet files hold outcomes only.

**What a verdict counts, fixed before any run (`benchmarks/case_v.py`).** Cyclotron only, 120 macroparticles, Hermite, 360 steps per turn. The tunes are compared with the tables of `case_t_drift`, condition by condition, and any difference stops the run.
- Machine setting: `rf_mhz`, `dee_kv`, harmonic from T0's rule, field scale = `b0 (1 + field error)` / T0's nominal `b0`, the field error being its value at the in-spec pass. The scale multiplies LIONS' per-particle magnetic coefficient, since `b_factor` in a deck is only printed. A check compares it with a rewritten map.
- Start: T0's phases (`machine.start_phases`, buncher and phase error included) and heights (`machine.start_heights`, same draws), `pz` 0, 0.091 MeV. T0 starts at 0.03 MeV.
- Phase: `lions_phi0` is the one conversion, T0 phase + crest, the crest being the median fitted crest at 0.091 MeV and above in `case_p_gain.parquet`. LIONS has one RF clock per bunch, so a phase is an arrival time: each particle starts before theta = 0 on the closed orbit, under half a turn away, with its electric kick off until it arrives. The closed orbit radius is scaled by 1 / field scale, exact for a uniform field. A check compares the sign and size of the phase motion with T0's update.
- Extraction: first theta = 0 crossing at radius >= the closed-orbit radius at that section whose mean radius equals the machine radius. T0's `rho >= radius` is a mean radius, so this is its counterpart, and a stronger field extracts at higher energy in both.
- Losses in LIONS: |z| above the 15 mm of `z_aperture`, leaving the map, and the turn limit of T0 (`machine.turn_limit`), still circulating counts as lost.
- `cos(phi) < 0.2` has no LIONS counterpart: the primary verdict applies no such rule, and particles behind the RF follow the dynamics. A second verdict adds T0's rule on top, lost at the first theta = 0 crossing below it. Both are reported.
- Space charge: none in LIONS. T0's term stays in the T0 column only.
- Septum, slit, deflector, steerers, quadrupole, spec terms: T0's closed forms (`machine.extract`, `Mission.spec_terms`) on both beams. The tunes keep T0's deflector and steerer settings.

**Metric.** In-spec agreement fraction; transmission, extraction energy and phase against radius for T0 and LIONS. Disagreement is reported as the result. There is no success threshold for this stage.

Every LIONS run writes one row to the dataset below.

**Results, 2026-11-02.** `benchmarks/runs/case_v/`, `benchmarks/case_v.py` at a39faa0 on CRIANN, one deterministic pass per tune, synthetic map. Tunes regenerated on the laptop at a653200: all 40 conditions end as in `case_t_drift`. On CRIANN, Nelder-Mead reaches the same 18 conditions but 13 of them at another evaluation, and the file with the map differs by platform, so tunes come from the laptop and maps from the site.

Tunes T0 calls in spec, and what LIONS says:

| Method | Tunes | LIONS in spec | LIONS with T0's `cos(phi) < 0.2` rule |
|---|---|---|---|
| PPO, seed 0 | 20 | 9 | 18 |
| Nelder-Mead | 18 | 5 | 17 |
| All | 38 | 14 | 35 |

Median [min, max] over the 38 tunes:

| Quantity | T0 | LIONS | LIONS with the rule |
|---|---|---|---|
| Transmission | 0.324 [0.212, 0.449] | 0.393 [0.263, 0.498] | 0.340 [0.216, 0.474] |
| Current, uA | 32.9 [30.2, 44.5] | 41.5 [33.8, 55.4] | 34.4 [30.3, 47.0] |
| Energy, MeV | 17.99 [17.93, 18.12] | 18.05 [17.90, 18.29] | 18.08 [17.95, 18.33] |
| Relative spread | 0.0015 [0.0012, 0.0019] | 0.022 [0.009, 0.036] | 0.018 [0.008, 0.037] |
| Lost power, kW (limit 0.6) | 0.548 [0.427, 0.600] | 0.620 [0.448, 0.944] | 0.516 [0.413, 0.624] |

- Every LIONS failure is the `lost` term: 24 of 24, and 3 of 3 with the rule. Energy, current, power and axis stay in spec.
- 19 of 38 tunes already sit above 0.9 of the lost-power limit in T0, as a tuner stops at its first read in spec.
- Survival against start phase: T0's window is symmetric. In LIONS it runs from about -120 to +60 deg, with 88% at -120 to -60 deg and 32% at +60 to +90 deg. Particles starting at -120 to -90 deg reach about -54 deg. Not explained. Candidate, not tested: phase motion at low energy in the invented central region. A start at higher energy would separate it.
- Spread is about 15 times T0's. Not explained. Candidate, not tested: a radial oscillation picked up in the first turns, as energy is read at a fixed radius.
- Losses over the 4560 particles: 667 leave the map at a median 0.025 MeV, 631 hit the z aperture at a median 0.047 MeV, 105 reach the turn limit at a median 12.9 MeV and carry most of the lost power outside the septum.
- Checks: closed orbit closes to 1.6 nm; scale by coefficient against a rewritten map, 2e-13 MeV after 20 turns; phase motion over 60 turns +2.14 and -2.13 deg against +2.16 and -2.16 deg from T0's update. Phase at first crossing against the set phase: median 0.43 deg, maximum 5.3 deg, growing with z0, as the off-plane field is large near the centre.
- Cost: 0.97 core-h for 38 tunes, 95 s per pass (median, 59 to 135 s), at 499 to 734 turn limits on 8 cores. Stragglers set the length: survivors take a median 196 turns.

### Verdict without the central region (registered 2026-11-02, before running)

**Question.** Do the phase asymmetry of survival, the energy spread and the lost-power gap of the verdict above come from the invented central region?

**Change.** Only the start. `benchmarks/case_v.py --start-mev 1.0`, closed-orbit energy nearest above 1 MeV: 1.0399 MeV, in `benchmarks/runs/case_v_1mev`. Same 38 tunes, same map, same definitions, one deterministic pass per tune. Crest: median fit at the energies above the start, 91.40 deg against 91.33 deg.

**T0's phases at that energy.** The T0 start phases and heights are used unchanged, each particle on the closed orbit at its phase. This keeps all 120 particles and adds no T0 rule. It ignores T0's phase motion and T0's losses between 0.03 and 1.04 MeV, and any adiabatic damping of z, absent from T0. T0's phase change over that range is computed for each tune and reported with the result.

**Metrics.** Each against its value from 0.091 MeV, R = value at 1.04 MeV / value at 0.091 MeV:
- Asymmetry: survival at start phase -120 to -60 deg minus survival at +60 to +90 deg, over all tunes. 0.562 from 0.091 MeV.
- Spread gap: median over tunes of LIONS minus T0 relative spread. 0.0205 from 0.091 MeV.
- Lost-power gap: median over tunes of LIONS minus T0 lost power, primary verdict. 0.090 kW from 0.091 MeV. With T0's rule it is already -0.014 kW, so it is reported and not attributed.

**Attribution, fixed before the data.** Per effect: R at or below 0.25, it comes from the central region; R at or above 0.75, it does not; between, partly, with the central region one contributor. A start at 1 MeV removes every low-energy effect at once, so a low R does not name which one.

Also reported, with no threshold: in-spec agreement with T0 with and without the rule, survival against start phase, median spread and lost power. Lost particles carry at least their energy at loss, so a higher start can raise lost power by itself: reported with the fates of the lost particles.

**Results, 2026-11-02.** `benchmarks/runs/case_v_1mev/`, `benchmarks/case_v.py` at 88957ca on CRIANN (job 3316806), one deterministic pass per tune, synthetic map.

| Start | LIONS in spec, of 38 | With T0's rule | Spread, LIONS, median | Lost power, LIONS, median | Lost power with the rule, median |
|---|---|---|---|---|---|
| 0.091 MeV | 14 | 35 | 0.022 | 0.620 kW | 0.516 kW |
| 1.04 MeV | 8 | 20 | 0.019 | 0.707 kW | 0.592 kW |

T0: spread 0.0015, lost power 0.548 kW. The 8 tunes in spec from 1.04 MeV are also in spec from 0.091 MeV. Failing terms from 1.04 MeV: `lost` 30 of 30; with the rule `lost` 18, `current` 2, `axis` 1. T0's phase change from 0.03 to 1.04 MeV, on the crest: median 0.35 deg, maximum 2.83 deg.

Registered attribution:

| Effect | From 0.091 MeV | From 1.04 MeV | R | Outcome |
|---|---|---|---|---|
| Asymmetry | 0.562 | -0.037 | -0.07 | from the central region |
| Spread gap | 0.0205 | 0.0172 | 0.84 | not from the central region |
| Lost-power gap | 0.090 kW | 0.177 kW | 1.96 | not from the central region |

Limits of this result, found after the data, not registered:
- The start does not remove the centre for every particle. Each one starting between -180 and -120 deg or between +90 and +180 deg first decelerates to below its start radius, so it still crosses the centre. Over -120 to -90 deg, 82% do.
- The registered asymmetry bands miss what remains. Survival moves to a new lobe: 0.80 at -150 to -120 deg against 0.09 at +120 to +150 deg, and 0.39 at -120 to -90 deg against 0.07 at +90 to +120 deg. Mirror bands agree only at 60 to 90 deg (0.56 and 0.52). The R above says the asymmetry of those bands went away. It does not say the machine is symmetric.
- Lost-power gap: particles reaching the turn limit rise from 105 to 450 of 4560, most at -120 to -60 deg, and they carry high energy. From 0.091 MeV those phases gain energy faster (survivors at -90 to -60 deg: median 273 turns against 334). The turn limit is T0's, so this gap depends on that choice. A longer limit was not run.
- Spread with T0's rule: gap 0.0168 to 0.0033, R 0.20. In the primary verdict most of the spread comes from particles off the crest. Within the rule's window most of it goes away with the centre.
- Lost power outside the septum below 2 MeV, median per tune: 0.002 and 0.003 kW. The higher start energy adds little by itself.
- Cost: 1.21 core-h of passes, 113 s per pass (median, 100 to 150 s), 13 min 33 s on 8 cores with the checks. Closed orbit closes to 6.3 nm. The maximum first-crossing difference of 359.9 deg is a wrap at +-180 deg, median 0.04 deg.

### Turn limit convergence (registered 2026-11-02, before running)

**Standing rule.** No invented unphysical rule enters a verdict. Each rule considered is checked and stated. T0's turn limit (`machine.turn_limit`, 3 W / gain + 50) is an invented numerical rule, and T0's `cos(phi) < 0.2` is an invented loss rule. From here on `cos(phi) < 0.2` is no verdict: the columns "with the rule" above stay only as a diagnostic of T0, and this study does not compute them.

**Question.** How much of the lost-power gap and of the in-spec verdict comes from where tracking stops?

**Change.** Same 38 tunes, same map, start 0.0909 MeV, one deterministic pass per tune, `benchmarks/case_v.py limit`, output `benchmarks/runs/case_v_limit`. One pass to 4 times T0's limit per tune, read at 1, 2 and 4 times it. The reading at 1 times must reproduce `benchmarks/runs/case_v`.

**Classes, at each limit, counts and energy.** Extracted. Lost: |z| above 15 mm, or leaving the map, the two apart, the map edge split by `r_end_m` into inner and outer. Still circulating: no fate is assigned. Lost power and the verdict are reported with and without the energy of circulating particles.

**What ends a particle, from the code.** In LIONS itself, on this deck, nothing does. `apply_traps` returns at once with no trap circle, and this deck has none, so its z limits of +-0.1 m remove nobody. `check_box` only switches the fields off outside the map and those limits. `lions.cli.track` runs to its last step. The removals are rules of `case_v.py`, and neither is a verified aperture:
- |z| above 15 mm: T0's `z_aperture`, illustrative, no source.
- Map edge: r below 5 mm or at or above 0.4975 m. The inner one is the end of the map grid. The field is unknown there, and nothing physical sits at 5 mm. The outer one is LIONS' own margin of 2 cm inside the map's 0.5175 m.

**Not modelled, so a circulating particle cannot end through them:** space charge, stripping and charge exchange, the full 3D map (`docs/guide/01_overview.md`), residual gas, hardware apertures, a real central region and septum. The extraction radius is the counterpart of T0's, with no deflector tracked.

**Convergence, fixed before the data.** Between 2 and 4 times the limit, per tune: lost power and transmission change by less than F18's 0.5% reading noise, relative, at every tune, and no tune changes verdict. Lost power and verdict are tested with and without circulating particles, each stated. If this fails, the result is "not converged at 4 times", with the fraction circulating. The limit is not extended without reporting first.

**Results, 2026-11-02.** `benchmarks/runs/case_v_limit/`, `benchmarks/case_v.py` at 2e3cc59 on CRIANN (job 3316822), one deterministic pass per tune, synthetic map. The reading at 1 times reproduces `case_v` exactly: transmission and lost power differ by 0, no verdict differs.

**Not converged at 4 times, by the registered criterion.** Between 2 and 4 times, lost power with circulating particles moves by 0.5% or more on 8 tunes (largest 10.4%), without them on 5 tunes (largest 4.2%), transmission on 5 tunes (largest 1.25%). No tune changes verdict. Medians over tunes do not move. Still circulating at 4 times: 69 of 4560 particles, 1.5%, on 7 tunes.

| Limit | Turns | In spec, circulating counted lost | In spec, circulating left out | Extracted | |z| above 15 mm | Map edge (inner, outer) | Circulating |
|---|---|---|---|---|---|---|---|
| 1 times | 499 to 734 | 14 of 38 | 17 of 38 | 3157 | 631 | 667 (595, 72) | 105 |
| 2 times | 998 to 1468 | 14 | 17 | 3160 | 649 | 674 (601, 73) | 77 |
| 4 times | 1996 to 2936 | 14 | 17 | 3166 | 650 | 675 (602, 73) | 69 |

Median energy at 4 times: extracted 18.11 MeV, z 0.048 MeV, map edge 0.025 MeV, circulating 13.6 MeV. Lost power at any limit, median over tunes: 0.620 kW with circulating, 0.611 kW without.

Where the lost power comes from, median over tunes, at 4 times: T0's closed-form septum 0.602 kW, of 0.620 kW; z 0.0012 kW; map edge 0.0012 kW. The tuner's limit is 0.6 kW. Found after the data, not registered. The septum formula (`machine.extract`) multiplies the extracted energy by a loss fraction from `septum` and `r_size`, neither with a source, and the turn gain from tracking. LIONS extracts more particles than T0, so the same formula loses more. This is not a tracked result and no rule of the standing rule has verified it.

- Circulating at 4 times: energy 0.26 to 17.5 MeV, median 13.6 MeV; radius 0.054 to 0.425 m, below the extraction radius of 0.463 m; start phase -122 to -55 deg. Why they stay is not known. Their phase history is not recorded here.
- Also unverified: |z| above 15 mm (illustrative) and the inner map edge at 5 mm (end of a grid), which together remove 1252 of 4560 particles at low energy. Both change transmission, so both feed the septum term.
- Cost: 1.77 core-h, 97 s per pass (median, 58 to 543 s), 13 min 13 s on 16 cores. Extending the limit costs little: passes end when the last particle does.

## Stage B: reduced model

LIONS on the map tabulates revolution frequency, Qr and Qz against energy. The T0 turn loop reads the tables in place of its closed forms.

Isochronism, phase history and vertical amplitude come from the map. Betatron oscillations in r and the central region do not.

**Amendment, 2026-11-02, before the model ran.** The earlier success test, in-spec disagreement with LIONS, mostly measures T0's septum formula (turn limit study), so it is dropped. In-spec stays a game score only. Standing rule: no invented rule; each rule derived, from a checked source, or shown against tracking; a numerical limit shown converged; a labelled value never decides a physics result.

**Tables.** Built from independent settings, with no fit to any tune: LIONS Hermite closed orbits at the 30 energies of case P, no RF (path length, section radius, Qz, Qr), and the crest gains of case P at the design setting. All 38 tunes of `case_v_tunes.parquet` are held out.

**Rules of the model, `lions.game.reduced`, and how each is verified (`benchmarks/case_r.py check`).**

| Rule | Basis | Check |
|---|---|---|
| Energy: w + G(w) V cos(phi) per turn | Crest gains of LIONS; V linear because the potential is | LIONS crest gain at 60 kV against 40 kV |
| Phase: phi + 2 pi (f_rf / f_rev - h) per turn | Definition of the RF phase | Stage A: +-2.14 deg against +-2.16 deg |
| f_rev(p, s) = v(p) / L(p / s), L the closed-orbit path length, s the field scale | Exact: momentum p in s B has the orbit of p / s in B | Boris closed orbits in a scaled field |
| z = z0 sqrt(Qz0 (p / R)0 / (Qz p / R)) | Betatron action J = p Qz z^2 / (2 R), derived | Off-axis tracks of case P against energy |
| Section radius and extraction: r(p, s) = r(p / s), extracted at the first crossing with r >= 0.4633 m | Same scaling; same definition as the verdict | Labelled definition |
| Removed: \|z\| > 15 mm, r < 5 mm | Same labelled definitions as the verdict, not apertures of a machine | Labelled definition |
| Particle still circulating at the numerical turn limit reported apart; limit read at 1, 2, 4 times T0's | Numerical | Convergence, as the LIONS study |

Not a rule of physics, reported as unverified: below 0.0909 MeV, G is held at its lowest valid value and r proportional to p. A decelerating particle follows the two update rules until r < 5 mm. Per-particle fate against LIONS checks this. There is no phase cut, stall, clamp or septum in the turn loop. Septum, slit, deflector, steerers and quadrupole stay T0's closed forms through `machine.extract` and are not scored here.

**Success.** On all 38 tunes, reduced model against LIONS, with T0 against LIONS beside it as the baseline. Median absolute error over tunes:

| Quantity | Threshold | Tied to |
|---|---|---|
| Transmission before the septum | at most 1/120 | One macroparticle, the resolution of a pass; finer than this the 0.5% noise cannot be resolved |
| Mean extraction energy | below 0.5%, relative | Reading noise |
| Relative energy spread | below 0.005, absolute | Reading noise of the energy |
| Phase against radius, rms over bins weighted by LIONS' counts | below 5.06 deg | Largest slip LIONS itself shows on a centred crest particle (off-axis gate), which this model has no term for |
| Pass time | below 0.15 s | Refresh; on CRIANN `debug`, one core, condition stated, and on the laptop |

The model must pass every line and also be closer than T0 on each quantity. Failing a line is reported as such. Thresholds are not changed after the data. Reported besides: per-particle fate agreement, survival against start phase, turns on crest, largest errors, convergence with the turn limit.

**Result: the reduced model fails four of the five lines, and is not closer to LIONS than T0.** `benchmarks/case_r.py`, CRIANN job 3317035 at c5241a0, tables from that job. One deterministic pass per tune, against `benchmarks/runs/case_v`. The laptop gives the same numbers. Synthetic map.

| Quantity, median absolute error over 38 tunes [min, max] | Threshold | Reduced | T0 | Outcome |
|---|---|---|---|---|
| Transmission before the septum | 0.0083 | 0.108 [0.017, 0.192] | 0.117 [0.025, 0.183] | Fail |
| Mean extraction energy, relative | 0.005 | 0.0056 [0.0002, 0.0094] | 0.0025 [0.0001, 0.0131] | Fail, and T0 closer |
| Relative energy spread | 0.005 | 0.0204 [0.0074, 0.0349] | 0.0205 [0.0073, 0.0349] | Fail |
| Phase against radius, rms, deg | 5.06 | 12.2 [5.3, 27.6] | 12.0 [3.5, 35.4] | Fail, and T0 closer |
| Pass time | 0.15 s | 40 ms median, 52 ms max, CRIANN `2tcourt`, one core, shared node | 34 ms | Pass |

Median value: transmission LIONS 0.696, reduced 0.579, T0 0.579; energy 18.054, 18.113, 17.993 MeV; spread 0.0221, 0.0015, 0.0015. Laptop pass time 19 ms median, 61 ms max at load 4.

Rules against their checks:

| Rule | Result |
|---|---|
| f_rev(p, s) = v(p) / L(p / s) | Verified: within 2e-7 of Boris closed orbits at s = 0.997 and 1.002, 1 and 10 MeV |
| Gain linear in V | Verified: 40 to 60 kV ratio 1.4951 at 0.275 MeV, 1.5009 at 2.52 MeV, against 1.5 |
| Path-length interpolation | At most 8.5e-6 with every other energy held out, on the coarser grid; about 0.1 deg over 220 turns |
| Betatron action | Partly: 3.25 mm against 3.35 mm tracked at z0 = 3 mm, 6.51 against 6.92 at z0 = 6 mm, 12 to 18 MeV. The error grows with amplitude |
| Decelerating particle, held rules below 0.0909 MeV | **Fails against LIONS.** Of 3157 particles LIONS extracts, the model loses 537: 381 removed at the map edge after a median of 5 turns, where LIONS takes 276, and 156 still circulating |
| Numerical turn limit | Not converged: extracted 2686, 2776, 2786 at 1x, 2x, 4x; 7 tunes change from 2x to 4x. LIONS is steadier (3157, 3160, 3166) |

Per particle, of 4560: extracted in both 2620, LIONS only 537, reduced only 66, neither 1337. LIONS' 631 |z| removals become map-edge removals here: the model has no low-energy z loss.

Extracted fraction by start phase:

| Start phase, deg | -180 to -150 | -150 to -120 | -120 to -90 | -90 to -60 | -60 to 0 | 0 to 60 | 60 to 90 | 90 to 120 | 120 to 150 | 150 to 180 |
|---|---|---|---|---|---|---|---|---|---|---|
| LIONS | 0.13 | 0.16 | 0.87 | 0.89 | 1.00 | 0.96 | 0.32 | 0.07 | 0.08 | 0.08 |
| Reduced | 0.00 | 0.00 | 0.02 | 0.49 | 0.99 | 0.96 | 0.48 | 0.00 | 0.00 | 0.00 |

Agreement holds within 60 deg of the crest, where turns to extraction agree too (median +1, 5th to 95th percentile -2 to +4, |phi start| < 30 deg). Outside that, the two update rules alone do not describe the particle.

What the model cannot represent, found after the data:
- Radial motion. Spread among particles within 30 deg of the crest is already 0.0068 in LIONS against 0.0015; a spread of 0.022 corresponds to about 5 mm at the extraction radius. Off-crest bands add more: 0.060 at +60 to +90 deg, mean energy 16.8 MeV. Extraction here is a radius test, and a particle oscillating radially crosses it early or late. Radial oscillation as the cause is a candidate, not tested.
- The phase lobes at -120 to -60 deg. Candidate: a large energy change at low energy moves the orbit centre, which shifts the gap-crossing phase; the map's central region is invented. Not tested.

This table model does not make the game's physics closer to LIONS. It has no invented cut and runs at T0's speed, and it is not wired into the arcade.

### Does radial motion explain the energy spread? (registered 2026-11-02, before running)

**Question.** The LIONS energy spread is 0.0221 against T0's 0.0015, and already 0.0068 within 30 deg of the crest. Does a radial oscillation at the extraction radius explain it? `benchmarks/case_o.py`, same 38 tunes, start at 0.0909 MeV and at 1.04 MeV, T0's turn limit, CRIANN, one deterministic pass per tune. `reduced.py` is not changed here.

**Recorded.** Per particle and crossing of theta = 0: time, section radius, energy, phase, z. `case_o_history.parquet`, units in its metadata.

**Prediction, not a fit to the answer.** For an extracted particle at scale s, x = r - r_co(p / s) on the closed-orbit table of case P. The fit is x = c + a cos(2 pi q n) + b sin(2 pi q n), q free on a grid from 0.005 to 0.12 per turn, on the 60 crossings before the last one, never on the last. Fewer than 30 crossings: no fit, counted. The prediction is the energy of the closed orbit at r_ext - x(last), from the 0.4633 m radius of the verdict. Using the last crossing would be a tautology, since energy and radius there define x.

**Metric.** Fraction of the within-tune variance of extraction energy explained, pooled over the 38 tunes, offset per tune free, slope 1. Reported within 30 deg of the crest and over all extracted particles, separately. Beside it, two rivals with the same metric: a constant offset c with no oscillation, and no radial term at all (r_ext plus half the last-window gain per turn). Also the predicted spread against the actual one per tune, and the fraction of extraction energies inside w(r_ext -+ A) with one turn gain (0.1 MeV) of margin.

**Outcome, per subset.** Supported at 0.8 or above. Refuted below 0.5. Partial between. One turn of overshoot alone gives about the 0.0015 of T0, about 5% of the variance at 0.0068, so 0.8 leaves room for it.

**Where A comes from.** Action proxy A^2 p (Qr close to 1), late window against a window of 60 crossings after the first 5, within 30 deg of the crest, particles with at least 125 crossings. Compared with the start at 1.04 MeV, which begins on a closed orbit above the invented centre:
- A from the centre: late A within 30 deg at the 1.04 MeV start is below half of its value at the 0.0909 MeV start.
- A from later: it is above that, or the action ratio late / early is outside 0.67 to 1.5.
- A second-harmonic or Qr = 1 effect from the map or from the dees would show as the second case. This study does not separate them.

**Also reported, no decision taken.** Amplitude against start phase. Turn separation r_last - r_prev per tune. Distribution of radii on the last two crossings against r_ext. No blade position or thickness is chosen.

**Results, CRIANN jobs 3317533 and 3317534.** `benchmarks/case_o.py`, record at 065dd41, analysis at 454be35 (the recording code is the same). Spread and mean energy reproduce the verdict tables exactly. Every extracted particle has a fit. History is on CC-IN2P3 in `/sps/m4cast/iRIS/_results/_results_criann/` (`case_o*/criann-LIONS-simulation/case_o_history.parquet`, 31 and 39 MB; run index there).

| Start | Subset | Particles | Oscillation fit | Constant offset | No radial term | Predicted / actual spread | Outcome |
|---|---|---|---|---|---|---|---|
| 0.0909 MeV | Within 30 deg | 1462 | 0.916 | 0.009 | -0.004 | 0.00685 / 0.00687 | Supported |
| 0.0909 MeV | All extracted | 3157 | 0.975 | -0.038 | 0.001 | 0.0204 / 0.0221 | Supported |
| 1.04 MeV | Within 30 deg | 1462 | 0.646 | 0.083 | -0.000 | 0.00252 / 0.00275 | Partial |
| 1.04 MeV | All extracted | 3129 | 0.979 | -0.036 | -0.004 | 0.0185 / 0.0188 | Supported |

Extraction energies inside w(r_ext -+ A), with one turn gain of margin: 0.994 to 0.998.

Where A comes from: late A within 30 deg is 2.55 mm from 0.0909 MeV and 0.72 mm from 1.04 MeV, a ratio of 0.28, which meets "A from the centre". The action ratio late / early is 1.87 from 0.0909 MeV and 1.69 from 1.04 MeV, outside 0.67 to 1.5, which meets "A from later". The two registered conditions are not exclusive, a flaw of this registration: most of the amplitude comes from below 1.04 MeV, and action also grows afterwards.

| Start phase, deg | -180 to -120 | -120 to -90 | -90 to -60 | -60 to -30 | -30 to 0 | 0 to 30 | 30 to 60 | 60 to 90 | 90 to 180 |
|---|---|---|---|---|---|---|---|---|---|
| Late A, mm, from 0.0909 MeV | 7.0 | 5.3 | 4.9 | 4.2 | 3.2 | 1.7 | 3.5 | 22.4 | 9.8 |
| Late A, mm, from 1.04 MeV | 1.9 | 1.9 | 2.0 | 1.5 | 0.78 | 0.64 | 1.9 | 3.2 | 22.3 |

Turn separation r_last - r_prev, median per tune: 1.45 mm [1.08, 2.02] from 0.0909 MeV, 1.18 mm [0.98, 1.54] from 1.04 MeV. It is never zero or negative. Radii on the last two crossings against r_ext, 5 to 95%: last +0.07 to +1.79 mm and previous -1.84 to -0.06 mm from 0.0909 MeV; +0.05 to +1.30 mm and -1.35 to -0.05 mm from 1.04 MeV. Medians across particles of late A exceed the turn separation from 0.0909 MeV (2.55 mm within 30 deg against 1.45 mm) and not from 1.04 MeV (0.72 mm against 1.18 mm). No blade is chosen here.

Found after the data, not registered:
- The partial outcome at 1.04 MeV is near the limit of the metric. One turn of overshoot, about 0.0015, is about 30% of the variance at a spread of 0.00275, not the 5% assumed at 0.0068.
- The spread depends on the definition of extraction at r_ext: a particle with an oscillating radius passes that radius at a different energy. A real septum selects by radius too, but this radius and this azimuth are chosen, not measured.
- A second cause of A, such as the gaps kicking the orbit centre with Qr close to 1, is not separated here.

## Surrogate of the LIONS pass (plan, thresholds fixed before any training)

**Inputs.** F18 has 8 knobs. Three are downstream (`deflector_kv`, `steer_x`, `source_ua`). Hidden errors merge with knobs: the field error scales `b0`, the phase error shifts `phase_deg`, and drift enters through the field error. That leaves 5 inputs: `rf_mhz`, effective `b0`, `dee_kv`, effective `phase_deg`, `buncher`.

**Particles are independent.** LIONS has no space charge, so one particle's fate depends on the machine setting and its own start. Phase and buncher only change the starting phase. The surrogate is therefore per particle: (`rf_mhz`, `b0`, `dee_kv`, start phase, other start coordinates that matter) maps to (survives, turns, final energy, phase against radius). `Beam` is assembled from the 120 macroparticles, as T0 does. One LIONS run gives one sample per particle at a machine setting, leaving 3 machine inputs to cover.

**Features.** From T0's update, with G the peak energy gain per turn (continuous approximation, derived here):

`sin phi(E) = sin phi0 + (2 pi / G) * integral of (f_rf / f_rev(E) - h) dE`

Candidate features: `sin phi0`, the mismatch group Delta = (2 pi / G) * that integral, the field scale, the reduced model's prediction. For a constant relative frequency error d, Delta = 2 pi h d (E - E0) / G.

**Hypothesis to test first.** Fate depends on `rf_mhz`, `b0` and `dee_kv` mainly through Delta. Rival: the absolute field changes the extraction radius enough to need more inputs. A feature group is dropped if removing it keeps validation error below the 0.5% reading noise, in physical units. Groups, not single features: Delta correlates with its parts.

**Outputs.**
- Survival: a continuous margin (peak |phi| against the limit, loss energy), then a threshold.
- Final energy, turns: regression on survivors.
- Phase against radius or energy: curves cut short when a particle dies. POD modes are counted on the stage A runs, with gappy POD or a masked coordinate-based model for the cut curves.
- Any latent space is scored after decoding, in physical units. `Beam` is built from 120 macroparticles by T0's binning, and gates are scored on it.

**Steps.**
1. Dataset: Parquet with one row per particle, machine inputs and outcomes with units; metadata holds map hash, deck, commit, interpolation. Written from stage A on, so no run is wasted.
2. Sensitivity: which start coordinates change fate, on a few settings. Removes inputs before sampling.
3. Sampling: Latin hypercube over the search box of `lions.game.tuners`, in steps of 300, 1000, 3000 settings. Then active learning near the survival edge and along optimiser paths, where a tuner spends its time and where uniform sampling is thin.
4. Candidates, same data:
   - references: T0, reduced model, nearest neighbour;
   - baselines: pass level, 5 inputs to scalars and POD coefficients, with boosted trees and a multi-fidelity Gaussian process (reduced model plus LIONS); interpolated table on the surviving features; polynomial chaos, which also gives Sobol indices for step 2;
   - learned: per-particle coordinate-based MLP on the features with a margin head, predicting LIONS minus the reduced model; grey-box ODE, the phase equation stepped in coarse turn intervals plus a small learned correction; DeepONet, settings in one branch, position along the curve in the other;
   - conditional: autoencoder for curves, only if POD and the MLP miss the noise level. Autoencoder alone, then regressor from inputs to latent, then end to end. Latent size from validation reconstruction error;
   - symbolic regression on the residual, only if few features survive.
5. Verification: the tuners run on the surrogate, and the tunes they find run on LIONS.

**Validation set.** 200 Latin hypercube settings and 200 along optimiser paths, on conditions outside 10000 to 10019. Model and hyperparameter selection use this set only.

**Held-out sets, used once, on the selected model and the references.** 200 Latin hypercube settings in the box, and 200 settings along Nelder-Mead and PPO paths on conditions 10000 to 10019.

**Gates.**
- Accuracy: on both held-out sets, transmission and energy errors (median, 95th percentile) below the 0.5% reading noise of F18, and in-spec agreement with LIONS above that of the reduced model.
- Tuning: tunes found on the surrogate pass on LIONS more often than tunes found on T0 and on the reduced model, same 20 conditions, 5 PPO seeds. An agent exploiting model errors fails here.
- Speed: a pass below 15 ms on the laptop CPU, a tenth of the refresh.
- Gradients: trees and tables give poor gradients or none. If one wins for the game, a differentiable model is still needed for sim2real, and the best differentiable candidate is reported apart.
- Stop: if no candidate beats the reduced model at 3000 settings, stop and report it. The PyTorch tracker becomes the route to speed.

**Cost.** 95 s per pass of 120 particles, median over the stage A verdict on CRIANN, turn limit included. At that rate: 300 settings 8 core-h, 1000 settings 26 core-h, 3000 settings 79 core-h, on CC through laptop-driven `sbatch`. No agent runs on CC.

**Limits.** The surrogate is tied to one map and one machine. A new map means new data: on CIME it has to be retrained, and the steps above are the recipe. LIONS bilinear data is excluded (`docs/training/SPEC.md`). The beam-size check against Hermite in `TODO.md` precedes training.

## To do, not run: map-conditioned operator

**Goal.** A digital twin of an old machine, where drift, deviations and ageing are unknown. The map becomes an input, so a new or perturbed map needs no retraining, and the map itself can be inferred from readings.

**Model.** FNO or DeepONet, with the field map and the settings as inputs and the same outputs as above. Other ageing terms (dee voltage calibration, dee alignment, RF phase) are extra inputs, with priors of their own.

**Training maps.** Two routes, to compare:
- a family of synthetic maps: sectors, flutter, spiral, isochronism error;
- augmentation of a given map with prior knowledge: harmonic bumps, shim and trim errors, field-scale drift, centring errors.

Each perturbed map must stay physical. In the median plane, derivatives and `d2bz` are recomputed from the perturbed `Bz` with the vacuum field equations, never perturbed independently. Magnitudes come from a source or are marked illustrative.

**Questions, in order.**
1. Forward: leave-one-family-out error, against retraining a surrogate on the unseen map.
2. Identifiability: hide a perturbed map, give only control-room readings (radial probe, phase, current) and ask what is recoverable. Different perturbations may give the same readings. Report which ones can be told apart and at what noise. This decides whether a twin can be calibrated from routine logs or needs dedicated measurements.
3. Inverse: amortised or Bayesian inference of the perturbation with uncertainty, checked on hidden maps.
4. Real map: a PSI map as a local test only, never in training, so no trained model carries PSI data. CIME when available.

**Cost.** Unknown: settings per map times number of maps, likely above the 79 core-h of one map. To size after the one-map surrogate shows how many settings a map needs. Start only after the one-map gates, and on a user decision.
