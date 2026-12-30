# RingPol RAW Local Helpers

Local analysis framework for the **ring polarization observable** in $\Lambda$--jet systems. It
operates on both raw AODs and Hyperloop-derived data from outside the Hyperloop environment,
complementing the O2Physics tasks that run inside it: `lambdaJetPolarizationIons` (producer) and
`lambdaJetPolarizationIonsDerived` (consumer).

Everything here is post-processing. The consumer produces `ConsumerResults_<SUFFIX>.root`; the macros
in this folder turn that into signal-extracted yields, uncertainty estimates, QA and comparison
canvases.

## Contents

1. [Layout](#layout)
2. [The post-processing chain](#the-post-processing-chain)
3. [Conventions](#conventions)
4. [The longitudinal ring, $R_z$ (`useRingZ`)](#the-longitudinal-ring-r_z-useringz)
5. [Event mixing and resampling (`nProxyResamples`)](#event-mixing-and-resampling-nproxyresamples)
6. [The template correction (note 29)](#the-template-correction-note-29)
7. [Macro reference](#macro-reference)
8. [Appendix -- AO2D bit forensics in detail](#appendix----ao2d-bit-forensics-in-detail)

---

# Layout

| Subfolder | Contents |
|---|---|
| [`Local_framework/`](Local_framework) | Running the O2 DPL workflow locally on raw AODs: download helpers, path generators, multi-threaded execution scripts. |
| [`DerivedDataHY/`](DerivedDataHY) | Downloading and analyzing Hyperloop-produced derived data. Holds the train registry and the coordinator script. See its [own README](DerivedDataHY/README.md). |
| [`ConsumerResultsHY/`](ConsumerResultsHY) | Downloading and post-processing the output of consumers that already ran on Hyperloop. See its [own README](ConsumerResultsHY/README.md). |
| [`common/`](common) | What the scripts of the two folders above share: the registry reader and the grid download scripts. |
| [`closure/`](closure) | Closure tests: after a change in the macros or in the coordinator, are the plots, numbers and logs still the same? See its [own README](closure/README.md). |
| [`JsonExamples/`](JsonExamples) | Example DPL workflow configs (`.json`): both-hyperon, $\Lambda$-only, $\bar\Lambda$-only, and full QA with permissive $p_{\rm T}$ cuts. |

The C++ macros live at the top level of this folder. All but one are driven by
[`DerivedDataHY/run_all_wagons.sh`](DerivedDataHY/run_all_wagons.sh); each has its own section under
[Macro reference](#macro-reference).

| File | One line |
|---|---|
| `signalExtractionRing.cxx` | Signal extraction of $\langle R\rangle_S$ from the $\Lambda$ invariant-mass spectrum, by sideband fit or by equal-width window counting |
| `extractDeltaErrors.cxx` | Delta-method uncertainties on $\langle R\rangle$, preserving the numerator--denominator covariance |
| `makeCumulativeDCAdauProfile.cxx` | Robustness of $\langle R\rangle$ against tightening DCA cuts (the AEE probe) |
| `auxiliaryPerConfigPlots.cxx` | Per-config derivative plots: polarization vector fields, ring-observable 2D maps |
| `auxiliarySummaryPlots.cxx` | Cross-config aggregation: systematics, MC and toy-model overlays, the corrections, and the proof of concept against the sideband, mixed-event and pp controls |
| `zvtxBitForensics.cxx` | Bit-level and integrity QA of the raw derived AO2Ds, before any O2 abstraction |
| `signalExtractionRingTest.cxx` | Old development version of the signal extraction code |
| `mergeAODDerived.sh` | Merges AOD derived files prior to local analysis (this isn't really needed in any code. Just an early-version convenience) |

---

# The post-processing chain

`run_all_wagons.sh` runs seven steps for every (wagon, consumer config) pair enumerated from `train_registry.conf`. All macros are compiled ahead-of-time into native executables; none is run as an interpreted ROOT macro in production (`signalExtractionRing.cxx` absolutely cannot be ran in JIT-mode via root's CLI! It is just too heavy a code for that unoptimized execution)

| Step | Macro | Scope | Output folder |
|---|---|---|---|
| 1 | `runDerivedDataConsumer_HY.sh` | per config | `results_consumer/` |
| 2 | `extractDeltaErrors.cxx` | per config | `results_DeltaErr/` |
| 3 | `signalExtractionRing.cxx` | per config | `results_SigExtract/` |
| 4 | `makeCumulativeDCAdauProfile.cxx` | per config | `results_CumulativePlots/` |
| 5 | `auxiliaryPerConfigPlots.cxx` | per config | `results_AuxPerConfig/` |
| 6 | `auxiliarySummaryPlots.cxx` | per **wagon**, after all configs, choosing a specific subset of them | `results_consumer/` |
| 7 | `zvtxBitForensics.cxx` | per **wagon**, parallel, runs on AO2Ds themselves, but outside of O2Physics for (an honestly paranoid) QAing | `results_consumer/` |

Steps 2--5 are skipped for a pair whose step 1 failed. Step 7 reads the raw AO2Ds rather than any consumer output, so it also runs under `--post-process-only`.

---

# Conventions

> (this actually applies to most of the READMEs in this repo, but I realize I hadn't explicitly stated this anywhere, so here it goes!)

## Where documentation lives

**This README carries the physics.** Motivation, derivations, the reasoning behind a design choice, anything long enough to need equations (and to become nearly-ureadable in the scripts) -- all of it belongs here, where Markdown and MathJax (thankfully!) make it readable.

Each `.cxx` keeps a short header saying **what it is, how to invoke it, and what it needs to run**, plus a pointer back here. In-body comments are unaffected: they still explain most of the logic of the implementation, which is what a reader scrolling through the file actually wants, and are usually the most readable thing in it.

The rule exists because a sixty-line preamble is read once and skipped forever afterwards, while it pushes the real code below the fold on every subsequent visit. That is a really bad practice!

## Command-line signature

Every per-config macro takes the same two arguments, in essence:

```bash
./<macro>.exe <inputFilePath> <outputDirectory>
```

The output directory is explicit, not inferred from the input path, and is created recursively if absent. The output filename is derived from the input basename by substituting the prefix, e.g. `ConsumerResults_BothHyperons.root` becomes `ErrorPropagation_BothHyperons.root`.

The two per-wagon macros differ: `auxiliarySummaryPlots.exe` takes `<consumerDir> [mcRefDir] [ppRefDir] [toyModelPath] [doIndividualComparisons] [sigExtractDir] [massWindowSigma] [system] [ooRefDir] [subsampleDir] [subsampleLabel] [fullLabel]`, and `zvtxBitForensics.exe` takes a manifest and an output file (see its [appendix](#appendix----ao2d-bit-forensics-in-detail)).

## The consumer layout

Every ring observable lives under a single folder, `Ring/`. The four kinematic-cut families of the
old consumer (`Ring`, `RingKinematicCuts`, `JetKinematicCuts`, `JetAndLambdaKinematicCuts`) are gone:
a cut variation is now a consumer configuration of its own, with its own output file, like every other
systematic. No macro scans for families or takes a cut-folder argument any more.

| Folder | Holds |
|---|---|
| `Ring/<Proxy>/` | everything filled with that proxy's ring (see below) |
| `Ring/DeltaMethod/` | the leading-jet event tracker, read only by `extractDeltaErrors` |
| `IntegratedCuts/<Proxy>/` | the integrated $\langle R\rangle$ (`pRingCuts`, bin 1) and its mass split (`p2dRingCutsV0MassPeak`) |
| `RawPolarization/` | the polarization maps (`PolMaps/`) and the raw $P^{*}$ projections |
| `FakePolDrivers/` | the fake-polarization drivers: `ProxyEta/`, `PhiAEE/`, `CosHEE/`, `PhiStar/`, `ProxyZ/`, `CosHEEVsPhiStar/` |
| `EventMixingQA/` | the event-mixing QA (the pools and the borrows) |
| `ProxyDistortionQA/` | the distorted proxy against the collision's own one, for any proxy distortion: `RingOverlap/` and `AngularCorrelations/` (see [below](#any-distortion-proxydistortionqa-and-the-rotated-own-jet)) |
| `RzDiagnostics/` | the longitudinal-ring diagnostics (see [below](#rzdiagnostics-booked-only-with-useringz-or-useringzt)) |
| `TemplateInputs/<Proxy>/` | the two sides of the template correction (see [below](#templateinputs)) |
| `TemplateChecks/<Proxy>/` | the checks of the template correction's inputs (see [below](#the-two-channel-decomposition-and-templatechecks)) |
| `TemplateChecks/SelfProxy/<Proxy>/` | whether the V0's own daughters may have built its jet or be its leading particle (see [below](#the-candidates-daughters-in-its-proxy-templatechecksselfproxy)) |
| `SelectionFlow/`, `KinematicsQA/` | the V0 selection flow and the kinematic QA |

`<Proxy>` is `LeadJet`, `LeadP` or `SubJet`. `FakePolDrivers/` sits behind `doFakePolDiagnosticsQA`,
`EventMixingQA/` behind `doEventMixingQA` (with `doMixedEventProxies`), `ProxyDistortionQA/` behind `doProxyDistortionQA`
(with any `fakePolSwitches` proxy distortion), `TemplateInputs/` behind `doTemplateInputsQA` (with the jet-proxy ring reference, one species per lane),
`TemplateChecks/` behind `doTemplateChecksQA` and `TemplateChecks/SelfProxy/` behind `doSelfProxyQA` (both with the jet-proxy ring reference),
and `RzDiagnostics/` behind `useRingZ` or `useRingZT`. A folder behind a switch is simply **absent** when the switch is off. That
is a feature, not a fault: a config studying one thing should not pay for the rest.

For the per-config macros `Ring/` is **mandatory**: its absence exits `1`, because at that point the input is not the consumer
output it claims to be. Everything else is optional, and a missing optional object is reported, never
fatal.

### Inside `Ring/<Proxy>/`

| Subfolder | Holds |
|---|---|
| `AngularDependence/`, `EtaDependence/`, `PtDependence/`, `MassDependence/`, `EventLevelDependence/` | $\langle R\rangle$ against each variable |
| `KappaEff/` | the response moments (see [below](#kappaeff-always-booked-one-per-proxy-folder)) |
| `V0ProxyPairQA/` | the V0--proxy pair QA ($\Delta\varphi$, $\Delta\theta$, ...) |
| `RingMaps/`, `RingKernel/` | the ring planes and the projection kernel (LeadJet and LeadP) |
| `SigExtract3DInput/` | the three-dimensional inputs of `signalExtractionRing` (LeadJet) |

**Every proxy folder holds the same object names**: `Ring/LeadP/EtaDependence/pRingObservableProxyEta`
and `Ring/SubJet/EtaDependence/pRingObservableProxyEta` differ only by their folder. The folder says
which proxy, the name says what. Where a name refers to the proxy's own variable it says `Proxy`
(`ProxyEta`, `ProxyPt`, `ProxyPhi`). `nameMap_S0_to_C3b.txt` maps every path of the old layout to
its new one.

**No name carries a species either.** The species is chosen by the configuration (BothHyperons,
JustLambda and JustAntiLambda files), so every object holds whichever species its file carries, and
species comparisons are read across files.

### Ring reference direction and jet-free events

The ring observable is built around a reference axis $\hat t$,

$$\mathcal{R} = \frac{3}{\alpha}\,\hat p^{*}_{D}\cdot\hat n, \qquad \hat n = \frac{\hat t\times\vec p_\Lambda}{|\hat t\times\vec p_\Lambda|}.$$

By default $\hat t$ is the direction of each jet proxy (`LeadJet`, `SubJet`, `LeadP`). The configurable `ringDefinitionSwitches.ringRefDirection` replaces it with a single axis per collision:

| Value | Name | Reference $\hat t$ |
|---|---|---|
| 0 | `kJetProxy` | direction of each proxy (default) |
| 1 | `kEventPlane` | event-plane direction (not implemented: the derived data carry no event-plane angle yet) |
| 2 | `kFixedX` | the lab $\hat x$ axis |

`kFixedX` keeps the full 3D ring. Only $\hat t$ changes, so $\hat n \perp \vec p_\Lambda$ still holds and the boost properties of $\mathcal{R}$ are preserved. It is not a component projection like $\mathcal{R}_z$ (`useRingZ`). We use it to test whether the signal depends on the jet direction.

**Implementation.** The reference is the same for every proxy, so the ring is computed once per V0 and copied into the three proxy folders. The proxies then only classify the event: their $p_T$, $\eta$ and validity still drive the selections, the $\eta$ splits and the proxy-$p_T$ axes.

- Quantities tied to the reference follow it: $\Delta\varphi = \varphi_\Lambda - \varphi_{\text{ref}}$ (with $\varphi_{\text{ref}} = 0$, the Lambda azimuth itself), $\Delta\theta$, and the RingKernel $\hat t_z$ (identically zero, so the kernel collapses onto one $\hat t_z$ bin).
- Quantities tied to the jet stay with the jet: the PrimeJet coordinate system, $\eta_\Lambda - \eta_{\text{Jet}}$, the ProxyZ diagnostics and KinematicsQA.

**Restrictions** (fatal in `init()`):

- no `fakePolSwitches` proxy distortion with a collision-level reference, since there is no proxy direction to distort;
- `nProxyResamples > 1` requires a proxy distortion, since a deterministic reference (plain jets, `kFixedX`) would refill the same values in every pass.

#### Jet-free events: `useNoJetEventsOnly`

Available only with a collision-level reference (`ringRefDirection != 0`). Each proxy folder then holds the events **without** that proxy, each with its own threshold:

| Folder | Kept events |
|---|---|
| `LeadJet/` | no jet, or leading jet with $p_T \le$ `minLeadJetPt` |
| `SubJet/` | no subleading jet, or one with $p_T \le$ `minSubJetPt` (a hard leading jet may still be present though) |
| `LeadP/` | no leading particle, or one with $p_T \le$ `minLeadPPt` |

This gives granular control over what "no jet" means: a FastJet jet-$p_T$ threshold or a plain leading-particle cut. The table producer does not skim, so each class contains every collision with V0s and no proxy above threshold (FastJet and the leading particle are independent there).

- The class is the complement of the $p_T$ gate alone. With `doAnalysisLevelCutsJets` on, a proxy above threshold but outside the $|\eta|$ acceptance belongs to neither class.
- Sub-threshold proxies keep their kinematics, so the proxy-$p_T$ profiles (e.g. `pRingVsProxyPt`) continue the jet sample below threshold. Events with no table entry carry $p_T = \eta = \varphi = -999$ and land in the underflow.
- Since $\eta = -999 < 0$, entry-less events fill the negative side of every proxy-$\eta$ split, and their PrimeJet coordinate systems are meaningless.
- Outputs are tagged `_NoJetEvents`, matched downstream by exact `_`-separated token. Folder names are unchanged, so the tag is the only marker of this mode.

## Reporting: failures versus skips

`run_all_wagons.sh` prints two tables at the end, and they mean different things.

- **FAILURES** -- a step returned non-zero or crashed. Needs investigating; the log path is printed.
- **SKIPPED** -- a step had nothing to work on. The usual case is a wagon whose consumer has never
  been run, met under `--post-process-only`. Detected once per wagon rather than once per
  (config x step), which is what previously turned a single unprocessed wagon into a couple of dozen
  entries and buried the real failures underneath them.

Macro exit codes are binary on purpose: `0` for "ran", non-zero for "did not". A third code meaning "ran, but some optional folders were absent" was considered and rejected -- absent optional folders are the *common* case here, so encoding them as an exceptional status would make the exceptional path the default one.

Inside a macro, **nothing is skipped silently** (or at least, nothing in the last macro. I am still thinking if the other macros will have a proper no-silent-skip implementation). `auxiliarySummaryPlots` ends its log with a skip summary (see [its section](#the-skip-summary)); the per-config macros are still to follow.

## Logging

Each step logs under its own output folder, alongside its results:

```
results_DeltaErr/logs/extractDeltaErr_<SUFFIX>.log
results_SigExtract/logs/sigExtract_<SUFFIX>.log
results_CumulativePlots/logs/cumulDCA_<SUFFIX>.log
results_AuxPerConfig/logs/auxPerConfig_<SUFFIX>.log
```

The exceptions are the consumer's own wrapper/batch logs and the two wagon-level logs
(`auxSummaryPlots.log`, `zvtxBitForensics.log`), which stay under `results_consumer/logs/`.

---

# The longitudinal ring, $R_z$ (`useRingZ`)

## What the switch does

The consumer configurable `useRingZ` (default off) redefines the ring observable, for every proxy, as its projection on the beam axis:

$$R_z \;=\; P_z\,n_z,\qquad \hat n=\frac{\hat t\times\vec p_\Lambda}{\lVert\hat t\times\vec p_\Lambda\rVert}.$$

Nothing else in the consumer changes. Every object filled with the ring -- everything under `Ring/` and `IntegratedCuts/`, the `FakePolDrivers/` profiles and the Delta-method tracker -- then holds $\langle R_z\rangle$ under its usual name. The titles still read $\langle R\rangle$; the post-processing relabels them for $R_z$ files, and only where the meaning actually changes.

An $R_z$ output is identified **by its file name alone**: the consumer configs carry `_useRingZ` right after the family, as in `dpl-config-DerivedConsumer-BothHyperons_useRingZ_MixedEventProxies.json`, so every output follows as `ConsumerResults_BothHyperons_useRingZ_MixedEventProxies.root`. There is no marker object inside the file.

## The transverse variant, $R_z^T$ (`useRingZT`)

A second configurable, `useRingZT` (default off, exclusive with `useRingZ`: enabling both is fatal), redefines the ring as $R_z$ minus its helicity term,

$$R_z^T \;=\; \frac{3}{\alpha}\,\bigl(\hat p^{*}\!\cdot\hat z_T\bigr)\,n_z,\qquad \hat z_T=\hat z-(\hat z\cdot\hat p_\Lambda)\,\hat p_\Lambda ,$$

the projection on the beam axis made transverse to the $\Lambda$. Per candidate it is exactly $R_z-\tfrac{3}{\alpha}(\hat p^{*}\!\cdot\hat p_\Lambda)\,\hat p_{\Lambda,z}\,n_z$. The consumer computes the beam-axis component of $\hat p^{*}$ once per candidate, reusing `cosFakePol` $=\hat p^{*}\!\cdot\hat p_\Lambda$, and both longitudinal modes share every other code path.

Why it exists, in short (the derivations are in `LongitudinalRing.tex`): $R_z$ is exactly blind to every azimuthal structure of the acceptance, but $\hat z$ is not orthogonal to $\hat p_\Lambda$, so $R_z$ also sees the helicity component, which is frame dependent and where the HEE lives. $R_z^T$ removes it: it is frame independent and blind to the HEE and to the odd AEE harmonic, it has the **same signal** as $R_z$, and about $8\%$ more significance. What it gives up is the blindness to the even AEE harmonic. Which of the two handles this detector better is decided from data, by comparing both with the full ring.

**File tag and detection.** The configs carry `_useRingZT` right after the family. Since `_useRingZ` is a prefix of `_useRingZT`, every macro matches the **`_`-separated tokens** of a file name exactly, and checks `useRingZT` before `useRingZ`; no substring test is used anywhere.

**One semantic shift.** In this mode `pRingPerp*` holds the complement $R-R_z^T$, not $R-R_z$.

## Why it is cleaner

Write $\hat n=\cos\chi\,\hat\varphi+\sin\chi\,\hat\theta$ in the $\Lambda$ basis $(\hat p,\hat\theta,\hat\varphi)$, with $\chi$ the bearing of the proxy seen from the $\Lambda$ (the same $\chi$ as in the ring-geometry note). Because $\hat\varphi$ has no $z$ component, $n_z=-\sin\theta_\Lambda\sin\chi$, and the whole azimuthal group of the master equation -- the AEE fake, global polarization and $P_N$ -- drops out of $R_z$ **exactly**, candidate by candidate. Exactly, per candidate,

$$R_z=\sin^2\theta_\Lambda\,\bigl(\sin\chi\,P_\theta\bigr)\;-\;\sin\theta_\Lambda\cos\theta_\Lambda\,\sin\chi\,P_p .$$

What is left enters only with $\sin\chi$, which is odd between the two sides of the $\Lambda$ on which the proxy can sit (the **proxy sides**, $\Delta\varphi\gtrless0$; not to be confused with the A and C sides of the detector). The non-ring remainder therefore cancels up to the proxy-side imbalance $A_{\Delta\varphi}$, and $R_z$ has no large fake of its own. Two consequences follow:

- The denominator of the exact inversion is negligible, and the **linear subtraction** $R_{z,\rm true}=(R_{z,\rm meas}-R_{z,\rm fake})/\kappa_z$ is safe. Do not feed $R_z$ quantities into the full-ring Mobius formula: its denominator is written in terms of the full ring's fake.
- The response coefficient is $R_z$'s own, $\kappa_z$, not the full ring's $\kappa_{\rm eff}$ (see `KappaEff/` below).

The price is signal. $R_z$ keeps the ring with weight $n_z^2$, so near-side geometry retains about $0.45$ of the signal and $0.67$ of the significance.

## What is expected to vanish, and what is not

Several outputs of an $R_z$ run are **null tests**, and a non-zero value there is a finding, not a bug:

- **The ring kernel (`Ring/<Proxy>/RingKernel/`, and Sections 6--8 of `auxiliaryPerConfigPlots`).** The kernel exists to extract $B_\varphi$, which $R_z$ removes by construction. The profiles still fill and must be consistent with zero; the $B_\varphi$ and $M_0/M_1$ fits are meaningless and are read as nulls only.
- **$\langle R_z\rangle$ vs $\varphi_{\rm AEE}$.** It must be flat. Unlike the full ring, where binning in $\varphi_{\rm AEE}$ biases $\hat p^{*}\!\cdot\hat\varphi$ purely kinematically, $\hat p^{*}_z$ is independent of $\varphi^{*}_p$ for isotropic decays, so any structure is instrumental and proxy-side imbalanced. (For $R_z^T$ this is not a strict null: its helicity-free projection is not kinematically flat in $\varphi_{\rm AEE}$.)
- **`ringObservableOverJetZ`.** Built for the full ring's $\hat t_z$ invariance; not meaningful for $R_z$.
- **MixedEv** should give $R_z\approx0$. This is necessary but not sufficient: mixing cannot see fakes tied to the real jet's environment, and its $A_{\Delta\varphi}$ is not the data's.
- **pp** is zero only if vacuum fragmentation carries no ring. That is a physics question, not a closure test.

What survives in data besides the signal: the jet-$v_2$ times $v_2$-induced $P_z$ leak (entirely along $z$, so about twice as important relative to the signal as in the full ring), and any **field-odd** instrumental part. The solenoid field is the only thing in ALICE that breaks the mirror symmetry through the $(\hat z,\hat p_\Lambda)$ plane, which is what the proxy-side cancellation relies on.

## The two proxy sides, for free

Exactly, $n_z=\sin\Delta\varphi\,\sin\theta_t\sin\theta_\Lambda/\sin\Delta\theta$, so $\mathrm{sign}(n_z)=\mathrm{sign}(\sin\Delta\varphi)$, and zero is a bin edge of `axisDeltaPhi`. Hence:

- $A_{\Delta\varphi}$ comes from the halves of the existing `Ring/<Proxy>/V0ProxyPairQA/hDeltaPhi` counters;
- the $\langle R_z\rangle$ of each proxy side comes from integrating the halves of the existing `Ring/<Proxy>/AngularDependence/pRingObservableDeltaPhi` profiles;
- the **odd part** of $\langle R_z\rangle(\Delta\varphi)$ is pure leak, and the even part is signal plus any field-odd residue.

No dedicated object is booked for any of this.

## `RzDiagnostics/` (booked only with `useRingZ` or `useRingZT`)

The full ring is computed alongside the longitudinal ring **only** in these modes, and only to fill this folder. In what follows, $R_z$ stands for whichever longitudinal ring the file holds.

| Object | Content |
|---|---|
| `<Proxy>/pRingVsChi`, `<Proxy>/p2dRingVsChiVsMass` | $\langle R_z\rangle$ vs $\chi$, integrated and vs mass |
| `LeadJet/p2dRingVsDeltaPhiVsDeltaEta` | the same sectors in detector variables |
| `pRingPerpIntegrated`, `<Proxy>/pRingPerpVs{Mass,PhiAEE,DeltaPhi}` | the complement $R_\perp=R-R_z$, filled directly |
| `LeadJet/pCosSqThetaStarZVsMass` | the standard, unweighted $\langle\cos^2\theta^{*}_z\rangle$ |
| `pHelicityTermIntegrated`, `<Proxy>/pHelicityTermVsEtaLambda`, `LeadJet/p2dHelicityTermVsDeltaPhiVsMass` | the helicity term $R_z-R_z^T$: what $R_z$ contains, or what $R_z^T$ removed (the same quantity in both modes) |
| `<Proxy>/pNzVsEtaLambda`, `<Proxy>/pNzSqVsEtaLambda` | $\langle n_z\rangle$ (proxy-side balance) and $\langle n_z^2\rangle$ (signal weight) vs $\eta_\Lambda$ |
| `LeadJet/p2dRingVsDeltaPhiVsMassEtaPos`, `...EtaNeg` | the ring vs $(\Delta\varphi, m)$ per A/C hemisphere of the $\Lambda$: the sideband-sine test |

Paths are relative to `RzDiagnostics/`; `<Proxy>` is `LeadJet`, `LeadP` or `SubJet`. The profile names read `Ring` rather than `RingZ` on purpose, since this whole folder only exists in the longitudinal modes.

**The $\chi$ sectors.** Under the reflections $(\chi\to-\chi,\ \chi\to\pi-\chi)$:

| Sector | Weight | What lives there |
|---|---|---|
| $(+,+)$ | $\sin^2\theta\sin^2\chi$ | the signal, plus field-odd instrumental parts only |
| $(-,+)$ | $\sin\chi$ | $\Lambda$-kinematic fakes ($B_\theta$, HEE) times $A_{\Delta\varphi}$ |
| $(-,-)$ | $\sin 2\chi$ | the in-plane "towards-the-jet" component $P_e$, $\hat e=\hat p\times\hat n$ |
| $(+,-)$ | -- | null (needs both the field and a $z$ asymmetry) |

$P_e$ and the helicity component $P_p$ are parity-odd, so strong production cannot generate them: both are purely instrumental. $P_e$ enters $R_z$ but **not** the full ring ($\hat e\perp\hat n$), and event mixing is blind to it.

**$R_\perp$ is filled, not subtracted.** $\langle R\rangle-\langle R_z\rangle$ has the right mean, but $R$ and $R_z$ share every candidate, so quadrature errors on that difference would be wrong.

## `KappaEff/` (always booked, one per proxy folder)

All response coefficients share one form, the **cross moment**. With $u=\hat p^{*}\!\cdot\vec e=R/c_\alpha$ the unitless ring ($c_\alpha$ the polarization prefactor), $v=\hat p^{*}\!\cdot\hat n$ the unitless full ring, and $w=\vec e\cdot\hat n$ the projection weight,

$$\kappa=3\,\frac{\langle u\,v\rangle}{\langle w\rangle},\qquad
\begin{array}{lll} \text{full ring:} & u=v=\hat p^{*}\!\cdot\hat n, & w=1\\ R_z: & u=n_z\,\hat p^{*}_z, & w=n_z^2\\ R_z^T: & u=n_z\,\hat p^{*}\!\cdot\hat z_T, & w=n_z^2 \end{array}$$

The second moment $3\langle u^2\rangle/\langle w\rangle$, used before, is the response only when $\vec e$ is the signal direction itself, which is the case of the full ring and of no other projection. For $R_z$ it fails whenever the proxy sides or the A/C halves are unbalanced, and for $R_z^T$ it is off by the geometric factor $\langle n_z^2\sin^2\theta\rangle/\langle n_z^2\rangle\approx0.85$ even for a perfect detector (`LongitudinalRing.tex`, Sec. 4). The same four profiles per proxy, all vs mass and all in `Ring/<Proxy>/KappaEff/`, serve every mode:

| Object | Filled with | Used for |
|---|---|---|
| `pKappaNumVsMass` | $u\,v$ | $\kappa$ numerator |
| `pKappaDenVsMass` | $w$ | $\kappa$ denominator; the $R_z\to P_R$ conversion $R_z/\langle n_z^2\rangle$ |
| `pKappaNumTimesDenVsMass` | $u\,v\,w$ | $\mathrm{Cov}(uv,w)$, for the error on $\kappa$ |
| `pRingTimesDenVsMass` | $R\,w$ | $\mathrm{Cov}(R,w)$, for the error on $R_z/\langle n_z^2\rangle$ |

In full-ring mode $w\equiv1$, so the last three are trivially redundant. They are filled anyway so the post-processing never has to know the mode.

The same moments are also filled **per CheapSigExtract mass region**, on a two-bin axis built from the consumer's own flags: bin 1 is the sideband (`v0InMassWindow`), bin 2 the peak (`v0InMassPeak`), and anything else goes to the underflow. These are `pRingVsMassRegion`, `pKappaNumVsMassRegion`, `pKappaDenVsMassRegion`, `pKappaNumTimesDenVsMassRegion` and `pRingTimesDenVsMassRegion`, again in `Ring/<Proxy>/KappaEff/`, and their versions vs proxy $p_{\rm T}$ and vs centrality in `KappaEff/Differential/`. They feed `Corrections/CheapSigExtract/` and `RingVsLongitudinal_CheapSigExtract/` in the summary, and the last one gives $\langle R_z\rangle/\langle n_z^2\rangle$ of each region its exact covariance.

Three design points:

- **Unitless, on purpose.** $u$ carries no $\alpha$. $\langle R^2\rangle$ read off the existing profiles' spread would mix $\lvert\alpha_\Lambda\rvert\neq\lvert\alpha_{\bar\Lambda}\rvert$ in `BothHyperons`, and would not give the covariances.
- **Vs mass, per proxy.** $\kappa$ must be measured on exactly the candidates that make $R$, and the background's $\hat p^{*}$ distribution is not isotropic, so $\kappa_B\neq\kappa_S$ in general. The signal-region value comes out of the same sideband machinery as $\langle R\rangle_S$.
- **Ratios of means on one sample.** Each $\kappa$ and each $R_z/\langle n_z^2\rangle$ is a ratio of two means over the same candidates. First-order propagation needs only $\Sigma y$, $\Sigma y^2$ (which `TProfile` already stores) and the cross-product profile.

For the full ring the cross moment is the data-driven second moment of the correction framework, $\kappa_{\rm eff}=3\langle(\hat p^{*}\!\cdot\hat n)^2\rangle$, valid up to $O(\alpha P_{\rm true})$. For the longitudinal rings it is $\kappa=3\langle u\,v\rangle/\langle n_z^2\rangle$, which needs no symmetry of the acceptance at all.

## Post-processing in $R_z$ mode

- **Pairing.** Data, MixedEv, pp and MC must be read in the same mode, which the suffix guarantees.
- **Toy Model.** Its overlay is a full-ring prediction, so it is dropped for $R_z$ files.
- **Titles.** Relabelled downstream from $\langle R\rangle$ to $\langle R_z\rangle$, only for $R_z$ files.
- **Every macro reads the mode from the file names**, so `run_all_wagons.sh` needs no change: the per-config macros see one file at a time, and the summary picks up any `_useRingZ` and `_useRingZT` outputs in the wagon as extra families (`<Family>_RingZ/`, `<Family>_RingZT/`). See [its section](#auxiliarysummaryplotscxx).

---

# Event mixing and resampling (`nProxyResamples`)

> Like the longitudinal-ring section above, this one documents consumer code (`lambdaJetPolarizationIonsDerived`, in O2Physics), not a macro of this folder. It lives here until those details find a better README.

## What a mixed event is

With `doMixedEventProxies`, every proxy of a collision (`LeadJet`, `SubJet`, `LeadP`) is replaced by the same proxy of another collision, and the ring is then filled exactly as for data. The borrowed proxy is adopted **wholesale**: its $p_{\rm T}$, $\eta$ and $\varphi$ all come from the source (`applyProxyDistortion`, through the `borrowedPhysicalProxy` flag), so every fill works unchanged for data and mixed events alike. Its $p_{\rm T}$ is never rescaled with the target's direction, as an earlier version did through $|\vec p|\sin\theta_{\rm mixed}$: that put an $\eta$-dependent acceptance into the baseline, which is exactly what the baseline exists to isolate.

The $\Lambda$s, their decay kinematics and the acceptance and efficiency acting on them stay the target's own. Only the proxy direction changes, so any physical correlation between the proxy and the $\Lambda$ is lost while the acceptance fake survives. That is what makes the mixed events the $R_{\rm fake}$ of the corrections. Whether they also remove part of the true ring is a separate question (note 26 (`26 - EventMixingValidity`)), measured by the overlaps $\langle\cos\zeta\rangle=\langle\hat n_{\rm own}\cdot\hat n_{\rm mix}\rangle$ and $\langle\sin\zeta\rangle$ in `ProxyDistortionQA/RingOverlap/<Proxy>/` (integrated, and vs proxy $p_{\rm T}$, centrality and $z_{\rm vtx}$, with the distributions of $\cos\zeta$ and $\zeta$ beside them), and for the longitudinal rings by the $n_z$ moments of [their own section](#the-longitudinal-rings-overlap). The folder is not specific to mixing: every proxy distortion fills it ([below](#any-distortion-proxydistortionqa-and-the-rotated-own-jet)).

## Pools and binning

Collisions are paired within a dataframe, in bins of `axisPVz`, `axisJetPt` (the proxy $p_{\rm T}$) and `axisCentrality` (one `BinningPolicyBase<3>`, overflows ignored). There are three independent mixings, one per proxy, since a collision may have a leading particle and no subleading jet, and only collisions with a valid proxy are pooled. The pairing is done by hand (`buildMixingLut`): the collisions of each bin are listed in index order, and each is paired with the next `mixedEventWindowSize` collisions of its own bin. That reproduces the strictly-upper block combinations of the O2 policy exactly, in $O(MW)$ rather than $O(M^2)$ time, with $M$ the pooled collisions and $W$ the window. `mixingIdxGapSize > 0` additionally rejects partners within that many rows (a continuous-readout cannibalisation test, off by default).

Both sides of every pair feed each other's reservoir, so a collision borrows from earlier collisions as well as later ones: the sliding window has no forward-only bias, and each target sees at most $W$ candidates ahead and as many behind. A collision offered as its own source is fatal, although the pairing should already make that impossible.

Because the pools are binned on these axes, a borrowed proxy always lies in its target's own proxy-$p_{\rm T}$ and centrality bin. The differential corrections rely on this: they are booked on the same two axes, so each of their bins holds the same $\Lambda$s in data and in its mixed events.

## The reservoir: distinct sources, without replacement

The pools are built once, before the resampling loop. With $K$ = `nProxyResamples`, each target keeps $K$ **distinct** sources, drawn uniformly among its candidates by reservoir sampling with $K$ slots (Algorithm R): the $n$-th candidate offered fills slot $n$ while $n\le K$, and afterwards replaces a uniformly drawn slot with probability $K/n$. Every $K$-subset of the candidates is then equally likely. Pass $r$ of the resampling loop borrows from slot $r$.

**Sources are never repeated within a target.** A repeated source adds no new proxy direction, so it would only shrink the error bars. The draw is made even while the reservoir is filling, so $K=1$ is the old single-slot rule, draw for draw (the generator is seeded from `std::random_device`, so this cannot be checked bit by bit across runs).

**Short pools.** A target with $n<K$ candidates stores $n$ sources, and its passes $r\ge n$ borrow nothing for that proxy. Its $\Lambda$s then enter $n$ times instead of $K$, so in the resampled output a collision weighs $\min(n,K)$, while in the single-borrow output every target with a candidate weighs one. Collisions in sparse mixing bins, which are typically those with a hard proxy, are therefore underweighted. Cycling the sources (pass $r$ reading slot $r \bmod n$) would keep every weight at $K$ but repeat sources, which the rule above forbids. `CollLoopOutcome/<Proxy>/hMixedEventDistinctSources` measures how many targets are affected.

> **TODO.** Decide how short pools should be weighted. Until then, read the resampled outputs together with `hMixedEventDistinctSources`.

**Memory.** The pools store source slots (`int32_t`, $-1$ for none), not copies of the borrowed proxy: each borrow is rebuilt on read from the source collision's own caches. That is $4$ B per entry instead of $32$, which matters because $K$ multiplies it: about $120$ MB for $10^6$ collisions, $K=10$ and three proxies, against about $1$ GB for full copies. The pools are allocated only when mixing.

**Fatal configurations** (besides the rule of [the consumer layout](#the-consumer-layout) that `nProxyResamples > 1` needs a variable proxy distortion):

- `nProxyResamples > 1` with `forcePreviousJet`: the previous jet does not change between passes, so every pass would refill the same values.
- `nProxyResamples > 2 * mixedEventWindowSize` with `doMixedEventProxies`: no target can have that many distinct sources, so the extra passes would always be empty.

## What resampling does to the error bars

The resampled mixed events are a QA of the fake estimate, not a procedure the analysis relies on. They show what the fake looks like once the jet-sampling noise is averaged down, at the price of filling every $\Lambda$ up to $K$ times. Objects that do not depend on the proxy (the V0-only QA) gain nothing from the extra passes, and are never used for conclusions in these outputs.

The error bars come out smaller than in the single-borrow sample, partly for real and partly because the profile treats the $K$ entries of one $\Lambda$ as independent. How much of each is set by geometry. Write one mixed-event entry as $f=c\,\hat p^{*}\!\cdot\hat n$, with $c$ the ring prefactor, and let $\vec\mu=E[\hat n\,|\,\Lambda]$ be the mean ring normal of one $\Lambda$ over its possible mixed proxies. For a decay direction close to isotropic (any polarization is a small correction here) and independent borrows, the variance of $f$ splits into a part common to the $K$ entries of one $\Lambda$ and a part that changes from borrow to borrow:

$$A=\frac{c^2}{3}\,|\vec\mu|^2\quad(\Lambda\text{-common}),\qquad C=\frac{c^2}{3}\,\bigl(1-|\vec\mu|^2\bigr)\quad(\text{jet sampling}),\qquad A+C=\frac{c^2}{3}.$$

The mean over the $K$ entries of one $\Lambda$ has variance $A+C/K$, while the profile assumes $(A+C)/K$. Over $N$ $\Lambda$s, therefore,

$$\frac{\sigma^2_{\rm reported}}{\sigma^2_{\rm true}}=\frac{A+C}{K A+C}=\frac{1}{1+(K-1)\,\langle|\vec\mu|^2\rangle}.$$

Mixing decorrelates the proxy from the $\Lambda$, so $|\vec\mu|$ is only the residual, acceptance-driven anisotropy of the borrowed directions: the very fake the mixed events measure, and small. For $\langle|\vec\mu|^2\rangle=0.01$ at $K=10$ the reported error is about $4\%$ too small, not $\sqrt{10}$ times too small.

The Data $-$ MixedEv errors stay in quadrature, as everywhere. The mixed events reuse the data's $\Lambda$s, but their per-$\Lambda$ correlation is $\rho\simeq\langle\cos\zeta\rangle$, measured at $10^{-3}$ to $10^{-4}$, so quadrature over-covers negligibly (for the longitudinal rings it is $\rho_z$, [below](#the-longitudinal-rings-overlap)). `PerV0Subtraction/` measures $\rho$ directly ([its section](#perv0subtraction----the-paired-subtraction-and-the-error-it-saves)).

**Measuring $\langle|\vec\mu|^2\rangle$.** `IntegratedCuts/<Proxy>/pRingVsResamplingPass` (booked only for $K>1$, also with `forceRandJet` and `forceDatalikeJet`) holds the all-$\Lambda$ ring resolved by pass. The $K$ pass means share their $\Lambda$s, so the common part cancels in their scatter: their sample variance $s^2_{\rm pass}$ estimates $C/N$, while each bin's own squared error $\sigma^2_{\rm pass}$ estimates $(A+C)/N$. Hence

$$\langle|\vec\mu|^2\rangle\simeq1-\frac{s^2_{\rm pass}}{\sigma^2_{\rm pass}}.$$

With $K=10$ the scatter has nine degrees of freedom, so one profile pins $s^2_{\rm pass}$ down only to about $50\%$. The estimate is meant to say whether the correction is negligible, not to apply it.

## The longitudinal rings' overlap

$\langle\cos\zeta\rangle$ is the overlap between the mixed-event jets and the "true" jets, FastJet's version of the truth, as the full ring sees it: under the ansatz $\vec P=A\,\hat n$ of a true ring anchored on the own jet, it is the fraction of that ring the mixed estimator also carries. The longitudinal rings see the same overlap differently. Per candidate,

$$E[R_z\,|\,{\rm own}]=A\,n_z^2,\qquad E[R_z\,|\,{\rm mix}]=A\,n_z\,n_z',$$

with $n_z$ and $n_z'$ the beam components of the own and the mixed ring normals. $R_z^T$ gives the same, since $\hat n\cdot\hat z_T=n_z$. With `useRingZ` or `useRingZT`, `ProxyDistortionQA/RingOverlap/<Proxy>/` therefore also books $\langle n_zn_z'\rangle$ (`pNzOwnNzMix*`) and both norms, $\langle n_z^2\rangle$ (`pNzOwnSq*`) and $\langle n_z'^2\rangle$ (`pNzMixSq*`), on the same V0s, with the same weight and against the same four variables as `pCosZeta*`. The norms cannot come from `KappaEff/`: the mixed file's holds $\langle n_z'^2\rangle$ over all its V0s, and the own norm sits in the data file, over other candidates.

Two ratios follow, with one numerator and two meanings.

- **The leak fraction** $\lambda_z=\langle n_zn_z'\rangle/\langle n_z^2\rangle$ is about the means. It is the fraction of the true $R_z$ that the mixed estimator also carries, and therefore subtracts: $\langle R_z\rangle_{\rm data}-\langle R_z\rangle_{\rm mix}=A\langle n_z^2\rangle(1-\lambda_z)$, fakes aside. It is $R_z$'s counterpart of $\langle\cos\zeta\rangle$, a bias on the signal, and it needs a polarized sample to matter. `PerV0Subtraction/` draws it ([The true-ring contamination](#the-true-ring-contamination)).
- **The per-$\Lambda$ correlation** $\rho_z=\langle n_zn_z'\rangle/\sqrt{\langle n_z^2\rangle\langle n_z'^2\rangle}$ is about the fluctuations. The data and mixed rings of one $\Lambda$ share its decay direction, so their two values fluctuate together, and for isotropic decays $E[(\hat p^*\!\cdot\vec a)(\hat p^*\!\cdot\vec b)]=\vec a\cdot\vec b/3$ gives exactly this correlation, with $\vec a=n_z\hat z$ and $\vec b=n_z'\hat z$. It decides whether the Data $-$ MixedEv errors may be added in quadrature, and it is there with no polarization at all. `PerV0Subtraction/` measures it directly ([its section](#perv0subtraction----the-paired-subtraction-and-the-error-it-saves)); this is its isotropic-decay prediction.

For the full ring the two coincide, since $|\hat n|=|\hat n'|=1$ and both reduce to $\langle\cos\zeta\rangle$. For $R_z$ they differ by $\sqrt{\langle n_z'^2\rangle/\langle n_z^2\rangle}$: a borrowed jet is not on the near side of the $\Lambda$, so $n_z'$ is distributed differently (a toy gives $0.59$ against $0.46$). For $R_z^T$ the leak fraction is the same, while its correlation would need $\sin^2\theta_\Lambda$ in all three moments, which is not booked.

Both are second order in the half-turn asymmetry of the borrowed directions, like $\langle\cos\zeta\rangle$: $\hat t'\to-\hat t'$ flips every component of $\hat n'$, so $E[n_z'\,|\,\Lambda]$ vanishes for a source symmetric under it. A general field also leaks into $R_z$ through its in-plane component, as into the full ring (there through $\langle\sin\zeta\rangle$), and through its helicity component, to which the full ring is blind; note 26 (`26 - EventMixingValidity`) explains why neither is booked for $R_z$.

**Errors.** Each ratio takes the numerator's standard error over the denominator, without the covariance of the two, which would need a fourth profile, $\langle n_z^3n_z'\rangle$. With $a=n_zn_z'$ and $b=n_z^2$, the dropped part of the variance, relative to the kept one, is $(-2\lambda_z\,{\rm Cov}(a,b)+\lambda_z^2s_b^2)/s_a^2$, bounded by $2|\lambda_z|\,s_b/s_a$: of order $10^{-3}$ at $\lambda_z\sim10^{-3}$. In the toy, $a$ and $b$ are nearly uncorrelated (correlation $-0.001$) and the dropped part is $10^{-6}$. The same holds for $\rho_z$. The bound grows with $\lambda_z$, so where the overlap is not small the error bar is less accurate as well, next to a contamination that matters in its own right.

## QA

| Object (in `EventMixingQA/`) | Filled | Reads |
|---|---|---|
| `<Proxy>/hMixedEventWindowNeighbours`, `IndexQA/<Proxy>/hMixedEventDeltaIndexEligible` | while pairing | the forward-window occupancy and the index distance of every eligible pair |
| `CollLoopOutcome/<Proxy>/hMixedEventCandidates`, `h2dMixedCandidatesVsPt` | once per collision (pass 0) | candidates offered to each target, whose zero bin is the miss rate seen from the pool |
| `CollLoopOutcome/<Proxy>/hMixedEventDistinctSources` | once per collision, $K>1$ only | sources stored per target, whose mass below $K$ is the short-pool fraction |
| `CollLoopOutcome/<Proxy>/`, `SourceTargetDeltas/`, `IdentityChecks/` | every pass | each pass is a genuine borrow, so the miss rate grows by exactly the short-pool fraction |
| `IndexQA/<Proxy>/hMixedEventDeltaIndexSelected`, `SourceUsage/<Proxy>/` | every stored entry | a source appears at most once among a target's entries, so the usage counts distinct targets |

**On a resampled output**, check that the resampled $\langle R\rangle$ agrees with the single-borrow one within its error (the two estimate the same fake), that `DistinctSources` sits at $K$ for nearly every target, and that $1-s^2_{\rm pass}/\sigma^2_{\rm pass}$ is consistent with a small number.


## Any distortion: `ProxyDistortionQA/` and the rotated own jet

`RingOverlap/` and `AngularCorrelations/` compare the proxy actually used with the collision's own one, so they are not about mixing: every `fakePolSwitches` proxy distortion fills them, behind `doProxyDistortionQA` (on by default, and booked only when a distortion is on). The mixing-specific QA (the pools, the borrows and their deltas) stays in `EventMixingQA/`. The `pNz*Mix*` names of the longitudinal overlap predate the move: "Mix" there reads "distorted".

| Object (in `ProxyDistortionQA/`) | Filled | Reads |
|---|---|---|
| `RingOverlap/<Proxy>/pCosZeta*`, `pSinZeta*` | every pass, per V0 | the means of $\cos\zeta=\hat n_{\rm own}\cdot\hat n_{\rm dist}$ and $\sin\zeta$, integrated and vs proxy $p_{\rm T}$, centrality and $z_{\rm vtx}$ |
| `RingOverlap/<Proxy>/hCosZeta`, `hZeta` | every pass, per V0 | their distributions. $\cos^2\zeta+\sin^2\zeta=1$, so $\zeta$ alone (from $\hat n_{\rm own}$ to $\hat n_{\rm dist}$, right-handed about $\hat p_\Lambda$, in $[-\pi,\pi)$) carries the joint distribution, side included |
| `RingOverlap/<Proxy>/pNzOwnNzMix*`, `pNzOwnSq*`, `pNzMixSq*` | every pass, `useRingZ` or `useRingZT` only | the longitudinal rings' overlap ([above](#the-longitudinal-rings-overlap)) |
| `RingOverlap/hDegenerateOverlapsCounter` | every pass | the V0s skipped because they are collinear with either direction |
| `AngularCorrelations/<Proxy>/h2dDistortedProxyEtaVsOwnProxyEta`, `h2dDistortedProxyPhiVsOwnProxyPhi` | once per collision and pass | the distorted direction against the own one (x: distorted, y: own) |

What each distortion should show:

- **Rotated own jet** (`forceRotatedJet`): the $\eta$ diagonal exactly, a flat $\varphi$ map, and $\langle\cos\zeta\rangle$ equal to the fraction of the true ring the rotated reference keeps (note 29, sec. 10.1).
- **Random directions** (`forceRandJet`): $\langle\cos\zeta\rangle=0$, an identity check. The $\eta$ gate keeps the directions symmetric under $\hat t\to-\hat t$, which flips $\hat n_{\rm dist}$.
- **Smudge** (`forceJetDirectionSmudge`): $\cos\zeta$ piled near 1. **Perpendicular** (`forcePerpToJet`): a broad $\zeta$.
- **Mixed events and the previous jet**: what [the mixing section](#what-a-mixed-event-is) describes.

**The rotated own jet.** `forceRotatedJet` keeps each proxy's own $p_{\rm T}$ and $\eta$ exactly and redraws only its azimuth, uniformly in $[0,2\pi)$ and independently for each proxy. It is the reference that loses the azimuthal jet-$\Lambda$ correlation alone, while the event class and the $\eta$ correlation stay the data's own (note 29, sec. 10.1). Its pT and eta never change, so the gates of the artificial proxies (`gatePtOnArtificialProxies`, `gateEtaOnArtificialProxies`) are not applied to it: they would be no-ops. It may be resampled (`nProxyResamples > 1`). Its output file carries the `_forceRotatedJet` suffix, the column "Rotated Jet" of `auxiliarySummaryPlots`; with `doPerV0SubtractionQA`, `PerV0Subtraction/` gives Data $-$ rotated candidate by candidate.


---

# The template correction (note 29)

The fakes of the ring are corrected by a template: a prediction, bin by bin of the AEE profile `FakePolDrivers/PhiAEE/<Proxy>/p3dRingObservableVsPhiAEEVsProxyEtaVsMassRegion`, of what an efficiency blind to the jet produces, built from a $\Lambda$ side and a pair side booked apart (note 29, appendix A). This chapter documents the consumer objects the template is built from.

## The two-channel decomposition and `TemplateChecks/`

Every ring the consumer computes splits into two channels that depend on the $\Lambda$ alone, weighted by the bearing $\chi$ of the proxy seen from the $\Lambda$ (the $\chi$ of [Why it is cleaner](#why-it-is-cleaner)):

$$R=\cos\chi\,\mathcal C+\sin\chi\,\mathcal S,\qquad \cos\chi=\hat n\cdot\hat\varphi=\frac{n_yp_x-n_xp_y}{p_{\rm T}},\qquad \sin\chi=\hat n\cdot\hat\theta=-\frac{n_z\,|\vec p|}{p_{\rm T}},$$

with $\hat\theta=\tanh\eta\,\hat\rho-{\rm sech}\,\eta\,\hat z$ the $\Lambda$'s polar unit vector.

| Ring | $\mathcal C$ (`ringCosChannel`) | $\mathcal S$ (`ringSinChannel`) |
|---|---|---|
| full ring | $(3/\alpha)\,\hat p^*\cdot\hat\varphi$ | $(3/\alpha)\,\hat p^*\cdot\hat\theta$ |
| $R_z$, $R_z^T$ | 0 | $-(3/\alpha)\,b\,{\rm sech}\,\eta_\Lambda$ |

$b$ is the beam component of $\hat p^*$ that the longitudinal ring keeps (`protonStarRingBeamComponent`), and the longitudinal rings are pure $\sin\chi$ because $n_z=-\sin\chi\,{\rm sech}\,\eta_\Lambda$. $3/\alpha$ is the ring's own prefactor, sign flip of `forcePolSignQA` included. The channels sit in `V0RingInputs`, and $\cos\chi$ and $\sin\chi$ in each proxy's `ProxyRingCache`.

`TemplateChecks/<Proxy>/` is booked behind `doTemplateChecksQA` (on by default), and not with a collision-level ring reference. It is filled for every V0 with a valid proxy, in every pass, with the reference actually used:

| Object | Reads |
|---|---|
| `hTwoChannelResidual` | $R-(\cos\chi\,\mathcal C+\sin\chi\,\mathcal S)$: float rounding only, below $2\times10^{-6}$ in every ring mode (`axisTwoChannelResidual`, $\pm10^{-5}$). An entry in the under- or overflow is a bug |
| `h2dCosChiVsProxyEta`, `h2dSinChiVsProxyEta` | the distributions of $\cos\chi$ and $\sin\chi$ vs $\eta_{\rm Proxy}$, on the AEE profile's `axisEta`. The pair side's means are their profiles, and $\langle\sin\chi\rangle$ shows the balance between the two proxy sides |


## The candidate's daughters in its proxy (`TemplateChecks/SelfProxy/`)

The proxies are built without excluding the candidate's own daughters, so a daughter can be a constituent of its jet, or the leading particle itself. A jet that passes its threshold only thanks to the candidate's own proton is a selection fake: a ring of opposite signs on the two proxy sides, which reaches the constant through any imbalance between the sides (note 29). `TemplateChecks/SelfProxy/<Proxy>/` is booked behind `doSelfProxyQA` (on by default), not with a collision-level ring reference, and classifies every V0 with a valid proxy, from the collision's own proxy:

| Class | Proxy | Condition |
|---|---|---|
| 0 | all | no daughter in the proxy |
| 1 | LeadJet, SubJet | a daughter within `jetR` of the jet axis, and the jet above its threshold without it |
| 2 | LeadJet, SubJet | a daughter within `jetR` of the jet axis, and the jet at or below its threshold without it: the selection fake |
| 3 | LeadP | a daughter is the leading particle |

`p3dRingObservableVsSelfProxyClassVsProxySideVsMassRegion` holds $\langle R\rangle$ vs the class, the side of the proxy actually used ($\eta<0$, $\eta>0$) and the mass region; its entries per class are the counts. What to read: the fractions of classes 2 and 3, and whether class 2 shows rings of opposite signs on the two sides.

- **Within `jetR`** is an upper bound on "constituent": the jet finder may reject a daughter, which is displaced from the primary vertex. The threshold is this task's (`minLeadJetPt`, `minSubJetPt`); when the producer's is higher, class 2 is undercounted.
- **Class 3 is a kinematic match**, as the tables hold no track index: $p_{\rm T}$ within 1%, $|\Delta\eta|<0.01$ and $|\Delta\varphi|<0.05$. The window in $\varphi$ is loose because a daughter is measured at the decay vertex and the leading particle at the primary one. With the daughter's own direction at the decay vertex as the reference, $R$ would vanish exactly (the boost keeps $\vec p_D$, $\vec p_\Lambda$ and $\vec p_D^{\,*}$ coplanar); the stored direction differs from it by the track's bending, which for a high-$p_{\rm T}$ $\Lambda$ is comparable to the opening angle, so class 3 need not show $\langle R\rangle=0$.
- **Cost**: two distances, one subtraction and one fill per V0 and proxy, about 0.15 $\mu$s.
- **A rejection cut** (dropping classes 2 and 3 from a proxy's fills) is not implemented: every fill of the V0 loop is gated on the proxy's validity, so it would touch all of them. It waits for what these fractions show.

## `TemplateInputs/`

`TemplateInputs/<Proxy>/` is booked behind `doTemplateInputsQA` (on by default). It is not booked with a collision-level ring reference, nor in a `BothHyperons` lane, since the template is built per species (a warning says which). It is filled at the same place, and for the same candidates, as the AEE profile.

**The AEE profile.** `FakePolDrivers/PhiAEE/<Proxy>/p3dRingObservableVsPhiAEEVsProxyEtaVsMassRegion` stays one object at one path: it is booked with `doFakePolDiagnosticsQA` or with `doTemplateInputsQA`, so the template chain also runs with the diagnostics off (an info line says so). There is no copy of it in `TemplateInputs/`.

**The cells.** A cell $k$ is a bin of $(\eta_\Lambda,\ p_{\rm T}^\Lambda,\ u_\Lambda,\ \Delta R_{\rm own}/R,\ z_{\rm vtx})$ and of the mass region, with $u_\Lambda$ the $\Lambda$'s phase in a TPC sector:

| Axis | Binning | Notes |
|---|---|---|
| $\eta_\Lambda$ | `axisV0EtaCoarse` | 30 bins in $[-1.5,1.5]$ |
| $p_{\rm T}^\Lambda$ | `axisTemplatePtLambda` | 0, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10, 100 GeV/$c$, the last bin a catch-all. A candidate outside it would enter the AEE profile and no cell, so `init` stops unless it covers [`v0MinPt`, `v0MaxPt`] with `doAnalysisLevelCuts`, or starts at 0 without them (no $p_{\rm T}$ cut applies then; an info line recalls that the candidates beyond the last edge miss every cell). The template reads a cell's counts and sums only, never its coordinates, so a catch-all bin is as good a cell as any |
| $u_\Lambda={\rm frac}(n_{\rm folds}\varphi_\Lambda/2\pi)$ | `axisTemplatePhiLambda`, `templatePhiLambdaFolds` | 4 bins in $[0,1)$, with $n_{\rm folds}=18$ (`o2::constants::math::NSectors`): 0 and 1 are the sector edges, 0.5 the centre. $n_{\rm folds}=1$ gives the absolute azimuth; with 36 bins, the refinement test |
| $\Delta R_{\rm own}/R$ | `axisTemplateDeltaROverR` | 0, 0.5, 1, 2.5, 4, 25: core, edge, near, mid, far. $\Delta R_{\rm own}$ is the distance to the collision's own proxy, before any distortion, in units of `jetR` |
| $z_{\rm vtx}$ | `templateZVtxBins` | uniform over [$-$`maxZVtxPosition`, `maxZVtxPosition`], the event filter's range, so no candidate misses it. One bin by default (the axis costs nothing then); 4 for the PVz refinement test (`JustLambda_templateZVtx4`, `JustAntiLambda_templateZVtx4`) |
| mass region | `{2, 0, 2}` | bin 1 sideband, bin 2 peak, as the AEE profile. The gaps between the regions fill no cell |

| Object | Axes | Filled |
|---|---|---|
| `hnLambdaSide` | the cell, $\varphi_{\rm AEE}$ (`axisDeltaPhiCoarse`, in $[-\pi,\pi)$: a value the float cast rounds up to $\pi$ is folded back to $-\pi$), moment | first resampling pass only; moment 0, 1, 2 with the weights 1, $\mathcal C$, $\mathcal S$ |
| `hnPairSide` | the cell, $\eta_{\rm Proxy}$ (`axisEta`: 40 bins in $[-1,1]$, so the jets' and the tracks' acceptance edges, $\pm0.5$ and $\pm0.9$, are bin edges), moment | every pass, with the reference actually used; moment 0, 1, 2 with the weights 1, $\cos\chi$, $\sin\chi$ |
| `p3dRingAzimuthalPartVsPhiAEEVsProxyEtaVsMassRegion` | the AEE profile's | $\cos\chi\,\mathcal C$ |
| `p3dRingPolarPartVsPhiAEEVsProxyEtaVsMassRegion` | the AEE profile's | $\sin\chi\,\mathcal S$ |

The two sides are `THnSparseD` with Sumw2 on, as their weights are signed. Their axes carry titles and names (`etaLambda`, `ptLambda`, `phiLambdaPhase`, `deltaROwnOverR`, `zVtx`, `phiAEE` or `etaProxy`, `massRegion`, `moment`), since a THnSparse takes none from its title. The **moment axis** holds three histograms in one: moment 0, 1, 2 of `hnLambdaSide` stand for `hnLambdaSideCounts`, `hnLambdaSideCosChannel` and `hnLambdaSideSinChannel`, and those of `hnPairSide` for `hnPairSideCounts`, `hnPairSideCosChi` and `hnPairSideSinChi`. At the same CPU, it saves 20-40% of memory against three objects. The $\Lambda$ side is filled in the first pass only, because its cell fractions $N_k(b)/N_k$ are the same in every pass; filled in all of them, its Sumw2 errors would shrink by $\sqrt{n_{\rm passes}}$ for no new information. The two parts sum to the AEE profile V0 by V0 (the two-channel identity), and the polar part equals (Data $-$ mirror)/2 (note 29).

**The template.** For an efficiency blind to the jet (note 29, appendix A),

$$\text{Profile}(s,b)=\frac{\sum_k n(k\,|\,s)\,\frac{N_k(b)}{N_k}\,\bigl[\gamma_k(s)\,\Phi_k(b)+\sigma_k(s)\,\Theta_k(b)\bigr]}{\sum_k n(k\,|\,s)\,\frac{N_k(b)}{N_k}},$$

with $N_k(b)$, $\Phi_k(b)$ and $\Theta_k(b)$ the counts and the mean channels of `hnLambdaSide`, and $n(k\,|\,s)$, $\gamma_k(s)$ and $\sigma_k(s)$ the counts, $\langle\cos\chi\rangle$ and $\langle\sin\chi\rangle$ of `hnPairSide` in the slice $s$ of $\eta_{\rm Proxy}$.

**Binning.** Cells too coarse break the factorization the template assumes (the refinement test checks it). Cells too fine leak the signal: every candidate enters its own template with weight $1/N_k$, a fraction $K/N$ of the signal overall ($K$ populated cells, $N$ candidates), and $1/N_k$ locally. For OO the default cells give $K/N\approx10^{-5}$ (about 3200 populated cells for $3.5\times10^8$ candidates).

**Why a phase.** In OO, $\langle R\rangle$ vs $\varphi_\Lambda$ is not flat ($\chi^2/{\rm ndf}=142.5/39$ against a constant), and its largest single term is 18-fold, peaking at the sector centres: about half of the structure. Absolute bins wide enough to be affordable would average over several sectors and miss it, while the phase keeps it at four bins. The phase assumes every sector alike: it loses what is specific to one sector (a weak or dead one), and the absolute 36-bin refinement test measures what that costs the template. The phase is the $\Lambda$'s own, a blurred stand-in for where its daughters cross the sector edges: they bend in opposite directions, and the derived data hold no field polarity, so a dataset with both polarities averages the two mirror patterns ($u\to1-u$).

**In the summary macro.** `TemplateCorrection/` (see [its section](#templatecorrection----note-29s-template-correction)) reads these objects and builds the template.

**Cost.** Six THnSparse fills per V0 and proxy (three in the later passes). With the four phase bins, about 50 MB per proxy at full statistics (about 150 MB per wagon, against about 50 MB for all other histograms of the consumer), and about 27% more time per fill than with one bin (the tables grow, and miss the cache more often); 36 bins would take about 1.3 GB per wagon. Switching the two bookings to `kTHnD` (dense) makes the fills faster but takes more memory, with no other change.

---

# Macro reference

## `signalExtractionRing.cxx`

**Step 3**, once per config. Output: `results_SigExtract/signalExtractionRing_<SUFFIX>.root`.
Takes the usual two positional arguments plus optional `--key=value` flags; `--help` lists them all
with their current defaults.

> Note to self: More documentation on this can be found on scribble "`10 - RingSignalExtractionSummary.pdf`" under my `Thesis/Summaries and LaTeX scribbles/` folder (local, not in this repo. Those are scribbles!)

### Why it exists

The polarization measured inside the $\Lambda$ mass peak is not exactly the signal polarization. The peak region contains combinatorial background, and that background is **not guaranteed to be unpolarized** (or to appear unpolarized) -- it can dilute the signal, be polarized differently, or carry a distorted angular structure of its own. What the peak gives is the mixture

$$\langle R\rangle_{\rm meas} = f_S\,\langle R\rangle_S + f_B\,\langle R\rangle_B ,
\qquad f_S + f_B = 1 .$$
(assuming a linear separation of the two, which seems good enough a separation when we see $\langle R\rangle_B\approx \text{cst}$, outside the mass peak window)

Signal extraction is therefore mandatory, not a refinement. Writing $N$ for yields in the peak window and solving for the signal,

$$\langle R\rangle_S = \frac{N_{\rm peak}\langle R\rangle_{\rm peak} - N_B\langle R\rangle_B}
{N_{\rm peak} - N_B} .$$

Both $N_B$ and $\langle R\rangle_B$ under the peak come from extrapolating a sideband fit inward.

### How

Per bin of the differential observable ($\Delta\phi$, $\Delta\theta$, the three jet-side $\eta$
proxies, the $\phi_\Lambda - \phi_p^*$ AEE probe, and 3D slices in $p_{\rm T}^{\Lambda}$ and
leading-jet $p_{\rm T}$):

1. Project the mass spectrum and fit the peak for $\mu$ and $\sigma$.
2. **Peak window**, either $[\mu - n_\sigma^{\rm peak}\sigma,\ \mu + n_\sigma^{\rm peak}\sigma]$ or,
   when `--massPeakHalfWidth` is positive, $[\mu - w,\ \mu + w]$ in absolute mass.
3. **Background**, by one of the two methods below.
4. Integrate over the peak window. In other words **bin-counting**, then background subtraction via
   an integrated background estimate -- much safer than fitting everything together, which is
   retained only as QA in `ResultsCombinedFit/`.

Every window is a command-line option; none is hardcoded, including in the plot labels. Run with
`--help` for the full list and the current defaults.

### Inputs

Everything comes from the consumer's `Ring/` folder, plus three QA folders read before it. Paths are relative to `lambdajetpolarizationionsderived/`.

| Step | Reads | Notes |
|---|---|---|
| 2.6 | `SelectionFlow/h2dAnalysisLevelSelectionV0sVsMass`, `hAnalysisLevelSelectionV0s` | only with `doAnalysisLevelCuts` |
| 2.75, 2.8 | `FakePolDrivers/PhiAEE/<Proxy>/p2dRingObservableVsPhiAEEVsMass[Pos,Neg]ProxyEta`, `p3dRingObservableVsPhiAEEVsProxyEtaVsMass` | only with `doFakePolDiagnosticsQA` |
| 3--6 | `Ring/LeadJet/MassDependence/` (`hMassSigExtract`, the $\Delta\phi$ and $\Delta\theta$ profiles and their counters) | essential |
| 3 (integrated, eta) | `Ring/<Proxy>/MassDependence/pRingObservableMass`, `{p2dRingObservable,h2dCounter}ProxyEtaVsMass`, `Ring/LeadJet/V0ProxyPairQA/hPairedV0Mass` (fine peak reference) | per proxy, a missing one is skipped |
| 3 (kappa) | `Ring/<Proxy>/KappaEff/pKappa{Num,Den}VsMass` | |
| 7 | `Ring/LeadJet/SigExtract3DInput/p3dRingObservableDelta{Phi,Theta}VsMassVs{LambdaPt,ProxyPt}` | essential |
| 8 | `Ring/LeadJet/{AngularDependence,PtDependence,MassDependence}/pRingObservable*`, `Ring/LeadJet/pRingObservableIntegrated` | a missing one is skipped |

`<Proxy>` is `LeadJet`, `LeadP` or `SubJet`. A missing `Ring/` or a missing essential input exits with `1`: at that point the input is not the consumer output it claims to be, and an almost empty output file must not count as a successful run.

The AEE probe has one set of profiles per proxy: the species is chosen by the configuration (BothHyperons, JustLambda and JustAntiLambda files), not by the object. Its output folders and object suffixes are therefore the proxy alone (`HelicityEfficiencyQA_PhiLambdaPhiProtonStar[_EtaBinned]/.../<Proxy>/`), which is what `auxiliarySummaryPlots` reads.

### Two background methods

`--bkgMethod` selects between them. They fill the **same booked histograms** and write to the same
paths, so the post-processing chain is unaffected; the method is recorded in bin 7 of
`hExtractionStatus` and tagged on the QA canvases, so a file always says which produced it.

**`sideband`** fits the sideband counts density with a `polN` and, separately, the sideband
$\langle R\rangle(m)$ with a low-order `polN`, then extrapolates both inward.

**`window`** (the default in `run_all_wagons.sh`) counts two windows of the **same width as the peak
window**, one on each side, separated by a gap. Nothing is extrapolated for $\langle R\rangle$.

The motivation is composition, not simplicity: equal-width windows sitting close to the peak share
its kinematic and topological makeup, so acceptance distortions -- the azimuthal and helicity
efficiency effects -- act on the background sample the same way they act on the signal sample. A
fitted extrapolation cannot promise that.

> **The band half-width is never configured.** It is taken from the *realized* peak half-width, after
> bin snapping, whatever defined the peak window. That makes the equal-width invariant hold by
> construction rather than by two configured numbers agreeing, and it is why window counting works
> with a sigma-defined peak as happily as with a mass-defined one. `massSidebandGap <= 0` likewise
> means "one peak half-width", so the whole geometry follows the peak.
>
> Because the band width depends on the realized window, the counting happens *inside*
> `ComputePeakWindowYields`, after the window has been resolved -- not at the call site.

#### What window counting does and does not replace

It gives the background's **polarization**. It does **not** give the background **yield** under the
peak, except in the linear case, and that distinction decides the design. Working in $t = m - \mu$
with a background $A + Bt + Ct^2$:

$$\int_{\rm peak} = 2Aw + \tfrac23 C w^3, \qquad
\int_{\rm bands} = 2Aw + \tfrac23 C w^3 + 2C g^2 w + 2C g w^2 .$$

The $A$ and $B$ terms cancel exactly -- symmetric equal-width bands are **exact for any linear
background**, which is the real content of the equal-width choice. The curvature does not cancel, and
the excess grows as $g^2$: already at $g = w$ the bands carry $4Cw^3$ against the peak's
$\tfrac23 Cw^3$, a factor of six too much curvature, and worse the further out the bands sit.

So the **yield always comes from the fitted counts density**, integrated over the peak window, in
both methods. Only $\langle R\rangle_B$ changes. Fit what a fit is good at -- a smooth yield -- and
count what counting is good at, a composition-matched polarization.

#### Pooling the two bands

From the sums, never by averaging two per-band means:

$$\langle R\rangle_B = \frac{\Sigma_L + \Sigma_R}{N_L + N_R},
\qquad \sigma^2_{\rm cond} = \sum_j (n_j\,{\rm SEM}_j)^2 .$$

This is exactly what a single wider bin would have given. Averaging the two means and adding their
errors in quadrature would both shift the central value and inflate the error whenever the bands have
unequal statistics -- on a realistic test with a 4:1 imbalance, by 3.5% and a factor 1.4 respectively.

The background numerator under the peak is then $M = \langle R\rangle_B \cdot B$ with conditional
error $B\,\sigma(\langle R\rangle_B)$, which is the same relation the fitted route arrives at and
exactly what the covariance structure below already assumes. The two methods therefore share every
derived quantity and every propagated difference: running both on one input is a genuine
cross-check, not a comparison of two implementations.

#### Geometry validation

Structural errors are **fatal**, checked once at startup before any extraction runs: a peak window
with no width, a negative gap, or an outermost band edge off the mass axis. Every one of those is a
typo rather than a property of the data.

Realized widths after bin snapping are **not** fatal. On a variable-width axis exact equality may be
unsatisfiable whatever is configured, and aborting there would leave the macro unrunnable for a
reason only a consumer rebin could fix. Those are reported and stored in `hAchievedWindow` instead.

### Fixed mass windows

Everything above is relative to the fitted `mu`, which is refitted in every angular bin. Six options
replace that with absolute boundaries in GeV/c^2:

```
--signalMassMin   --signalMassMax
--leftSidebandMin --leftSidebandMax
--rightSidebandMin --rightSidebandMax
```

All six or none; any one left unset falls back to the sigma-relative windows. When set they govern
the peak window, both sideband graphs, and the window-counting bands -- `mu` is not consulted for
any of them.

**Why this is not a convenience.** The peak is **not Gaussian in the tails**: the fitted Gaussian
falls faster than the real `dN/dm` does, so a window quoted in fitted sigmas understates how far the
peak actually reaches. Only around 6 sigma is one reliably clear of it. A sigma-relative window
therefore does not mean what it says, and it means something slightly different in every angular bin,
since `mu` and `sigma` move. Naming the intervals in mass removes both problems at once.

Two consequences follow:

- The windows are **reproducible** across bins, wagons and reruns.
- A bin is no longer **rejected** because its peak fit failed. With fixed windows the peak fit
  defines nothing, so it is demoted to QA and only the sideband background fit can still reject a
  bin. That removes most of the unused-angular-bin problem. The count of bins kept this way is
  reported, with the caveat that their `MassFits` canvases are not to be trusted even though their
  yields are.

A worked invocation, with `sigma = 0.0017127606` and `mu = 1.1156830`, giving a `mu +/- 1 sigma` peak
and `[6, 7] sigma` bands on each side:

```bash
SIGEXTRACT_OPTS=(
  --bkgMethod=window
  --signalMassMin=1.1139702   --signalMassMax=1.1173958
  --leftSidebandMin=1.1036937 --leftSidebandMax=1.1054064
  --rightSidebandMin=1.1259596 --rightSidebandMax=1.1276723
)
```

Startup prints both widths and notes any mismatch. Equal width is a property of the window-counting
method, not of the sideband fit, so a mismatch is **reported and never fatal** -- unequal bands may
well be wanted deliberately.

> **The band label follows the windows.** `SidebandBandLabel` once read the sigma fields
> unconditionally, so a run with fixed windows printed "8-10 sigma" in the log and in every saved
> canvas legend while integrating named mass intervals. A wrong-window run would have been
> indistinguishable from a right one in the output.

#### Narrow bands and the point count

A band 1 sigma wide holds about two bin centres on the current mass axis, so two bands give four
points. `minSidebandPoints` derives from the polynomial order, and a `polN` fitted with
`TF1::IntegralError`-grade covariance wants `N + 3`. Four against five rejects every bin, which is
what an over-tight configuration looks like: not a crash, but `NO RESULT` everywhere.

In **window mode** the `<R>` sideband is counted rather than fitted, so its point count constrains
nothing and only the counts fit sets the requirement: `minSidebandPoints` derives to `bkgPolOrder + 2`
there. The starvation warning prints the realized band, how many bin centres the axis offers inside
it, and the three remedies with their costs, because they are not interchangeable: lowering
`--bkgPolOrder`, widening the bands (costs the composition match with the peak), or refining the
consumer mass axis (costs counts per bin).

### The windows, and why the binning decides them

The mass axis is finite and variable-width, so a request for $\mu \pm n\sigma$ is snapped to bin
edges and comes back **asymmetric and wider than asked for**. The realized window is recorded per
bin in `<extraction>/Diagnostics/` and per extraction in `hAchievedWindow`, and every log line quotes
the achieved range next to the configured one. Plot labels carry the *configured* value; only the
integrated canvases annotate the achieved one, where a single number is well defined.

Two consequences worth internalising:

- **The Gaussian coverage of the window must follow it.** The signal yield is the fitted Gaussian
  integral times the fraction of it inside the realized window,
  $\tfrac12\left[\mathrm{erf}\!\left(\tfrac{x_{\rm hi}-\mu}{\sigma\sqrt2}\right) -
  \mathrm{erf}\!\left(\tfrac{x_{\rm lo}-\mu}{\sigma\sqrt2}\right)\right]$, which reduces to
  $\mathrm{erf}(n/\sqrt2)$ for a symmetric window. A hardcoded constant tied to one $n$ (the file
  once carried `0.9999366`, i.e. $\mathrm{erf}(4/\sqrt2)$) biases the yield by 4.7% at $n=2$.
- **A bounded sideband band can be unfittable.** On a coarse mass axis a $[3\sigma, 5\sigma]$ band may
  hold fewer points than the polynomial needs, in which case every bin is silently invalidated.
  `main` therefore resolves the band once at startup, against the reference spectrum, and refuses to
  run with a message naming the three ways out.

### Design constraints worth preserving

**The sideband fit uses `TGraphErrors`, not `TH1`.** The fit domain is *discontinuous* -- two
intervals with a gap between them. A `TH1` cannot express that: fitting over the full range would
include the peak, and a fit sub-range can only ever be one contiguous interval. A `TGraphErrors`
holding only the sideband points states the domain exactly.

**Counts are fitted as densities; $\langle R\rangle$ is not.** The mass axis is not uniformly binned,
so raw per-bin counts would hand the fit a spurious shape that follows the binning. Counts and
$\sum_i r_i$ are *extensive* -- they scale with bin width -- so dividing by the width is meaningful,
and integrating over the peak window recovers counts. $\langle R\rangle$ is *intensive*: it does not
scale with binning, and dividing it by a bin width would be meaningless.

**The background numerator comes from a fit to $\langle R\rangle(m)$, not to $\sum_i r_i$.** This is
a correction to an earlier design and the reasoning matters. In the sidebands
$\mathrm{d}(\sum_i r_i)/\mathrm{d}m = \langle R\rangle_B(m)\cdot \mathrm{d}N_B/\mathrm{d}m$. With the
counts modelled as a `pol2` and $\langle R\rangle_B$ roughly constant, that product is itself a
`pol2` -- so fitting $\sum_i r_i$ with a `pol1` asserted that a quadratic times a constant is linear,
and the fit absorbed the mismatch by forcing $\langle R\rangle_B(m) = {\rm pol1}(m)/{\rm pol2}(m)$, a
ratio with poles wherever the denominator crosses zero. Fitting $\langle R\rangle$ directly removes
the misspecification, makes `pol0` the honest default (it is exactly the assumption sideband
subtraction has always made), and puts that assumption on a QA canvas where it can be checked.

With the fit done on $\langle R\rangle$, the background numerator is written as the counts-weighted
average of $\langle R\rangle$ over the window,

$$R_B^{\rm eff} = \frac{\int R(m)\,b(m)\,\mathrm{d}m}{\int b(m)\,\mathrm{d}m} = \sum_k p_k w_k,
\qquad w_k = \frac{\int (m-m_0)^k\, b(m)\,\mathrm{d}m}{\int b(m)\,\mathrm{d}m},$$

so that $N_B\langle R\rangle_B = R_B^{\rm eff}\cdot N_B$ by construction. Because $R_B^{\rm eff}$ is a
*linear* functional of the fitted coefficients, its variance is exactly $w^{\rm T}\,\mathrm{Cov}(p)\,w$
-- no gradient integration, and therefore none of the `IntegralError` roundoff failures.

**Polynomials are fitted in $(m - m_0)$, not in $m$.** The $\{1, m, m^2\}$ basis is nearly degenerate
over a 70 MeV range centred on 1.115: coefficients come out around $10^{12}$ with alternating signs
and cancel to $\sim 10^{9}$ at the peak. Double precision absorbs the *value*, but the parameter
covariance does not survive it -- `TF1::IntegralError` was reporting *cannot reach tolerance because
of roundoff error* with integral errors of several thousand counts. Since $\mathrm{Var}(N_B)$ feeds
every downstream uncertainty, this was a correctness problem, not a cosmetic one.

**Background uncertainty comes from the full covariance, computed in closed form.** The polynomial
coefficients are strongly correlated, so adding their individual `GetParError` values in quadrature
would be wrong. `TF1::IntegralError` does use the full covariance, and it was used here -- but it
failed on this fit, twice over, with two GSL errors that are two symptoms of one cause:

```
Error 18  cannot reach tolerance because of roundoff error   (before recentring)
Error 11  number of iterations was insufficient              (after recentring, same window)
```

`IntegralError` builds its integrand from `TF1::GradientPar`, which differentiates **numerically**
with respect to each parameter. ROOT has no way to know the model is linear in its parameters, so it
takes finite differences whose step comes from the parameter magnitudes -- and with a density-scale
$p_0$ of order $10^9$ beside much smaller higher coefficients, that gradient is numerically noisy.
Adaptive quadrature then cannot converge on it, whatever basis is used. Recentring was necessary and
did help; it was never going to be sufficient.

None of that work is needed. A polynomial **is** linear in its parameters, so

$$\int_a^b {\rm pol}N = \sum_k p_k I_k, \qquad
I_k = \frac{(b-m_0)^{k+1} - (a-m_0)^{k+1}}{k+1},$$

is exact in closed form, and because the integral is a linear functional of the coefficients its
variance is exactly $I^{\rm T}\,{\rm Cov}(p)\,I$ -- full covariance, correlations included, which is
the only reason `IntegralError` was wanted. No quadrature, no gradient, no tolerance to fail to
reach. `ShiftedPolIntegral` does this, and there are now zero `IntegralError` calls in the file.

The same trick supplies the variance of $\langle R\rangle_B^{\rm eff}$ in the fitted method: it too
is a linear functional of the fitted coefficients, so $w^{\rm T}\,{\rm Cov}(p)\,w$ is exact.

**A `TProfile3D` must be converted before projecting.** `Project3D("yx")` on a `TProfile3D` returns a
`TProfile2D` whose every cell holds the *grand mean* over all $z$ bins in range -- not what a sliced
analysis wants, and with errors that are wrong for this purpose. `BuildNumFromProfile3D` therefore
converts to a `TH3D` first, in which

$$\text{bin content} = \bar R \cdot N = \sum_i r_i, \qquad
\text{bin error} = \frac{\sigma_R}{\sqrt N}\cdot N = \sigma_R\sqrt{N} ,$$

the absolute sum and its correct error, which *are* additive under projection. Do not reintroduce a
direct `Project3D` on the profile.

The counts come from the same profile. The consumer no longer books 3D counters next to the `TProfile3D`s, since their bin entries hold the same numbers, so `CountsFromProfile3D` builds the `TH3D` of counts from `GetBinEntries` (Poisson errors, flows included). Its axes are rebuilt from the bin edges rather than through `TProfile3D::ProjectionXYZ`, which refuses the mixed fixed and variable-width axes the consumer books.

**A `TProfile2D` carries its own denominator.** `GetBinEntries` counts exactly the candidates that
went into the profile, so `CountsFromProfile2D` pairs a numerator and a denominator that cannot
describe different selections. That is what lets the AEE probe and the 3D slices run with no separately
booked counts histogram, and it is the safer pairing even where one exists.

### Error propagation

All derived quantities come from four primitives measured in the peak window: the counts $T$, the
ring numerator $N = \sum_i r_i$, and their sideband-extrapolated backgrounds $B$ and $M$. The
unconditional covariance, in that order, is

$$\mathrm{Var}(N) = \sigma_{N|T}^2 + \langle R\rangle_{\rm peak}^2\,\mathrm{Var}(T),
\qquad \mathrm{Cov}(T,N) = \langle R\rangle_{\rm peak}\,\mathrm{Var}(T),$$

and likewise for $(B, M)$ with $\langle R\rangle_B$, the peak block independent of the sideband block
because they are measured in disjoint mass regions. The extra $R^2\mathrm{Var}$ terms convert the
*conditional* `TProfile` variances -- the spread of $\sum_i r_i$ at fixed candidate count -- into
unconditional ones. Dropping them gives an answer that looks plausible and is wrong.

`FinalizeDerivedQuantities` computes everything from those primitives in one place, which is also
what lets the **angle-combined** results reuse it: independent angular bins have independent
primitives, so summing the primitives and running the same function on the totals is algebraically
identical to a single extraction over their union.

**Differences between the three ring observables must not be added in quadrature.** They are three
functions of the same four primitives:

$$\mathrm{Var}(\langle R\rangle_{\rm peak} - \langle R\rangle_S) =
\left(\tfrac1T - \tfrac1S\right)^2\sigma_N^2 +
\frac{\sigma_M^2 + (\langle R\rangle_{\rm peak}-\langle R\rangle_S)^2\mathrm{Var}(T)
+ (\langle R\rangle_B-\langle R\rangle_S)^2\mathrm{Var}(B)}{S^2},$$

$$\mathrm{Var}(\langle R\rangle_{\rm peak} - \langle R\rangle_B) =
\frac{\sigma_N^2}{T^2} + \frac{\sigma_M^2}{B^2}, \qquad$$

$$\mathrm{Var}(\langle R\rangle_S - \langle R\rangle_B) =
\frac{\sigma_N^2 + (\langle R\rangle_{\rm peak}-\langle R\rangle_S)^2\mathrm{Var}(T)
+ (\langle R\rangle_S-\langle R\rangle_B)^2\mathrm{Var}(B)}{S^2}
+ \left(\tfrac1S + \tfrac1B\right)^2\sigma_M^2,$$

with $S = T - B$. On a representative primitive set, naive quadrature **overstates** the first by
about 60% and **understates** the third by about 20%. The second comes out as exact quadrature,
because those two are measured in disjoint mass regions -- a free consistency check on the whole
construction. All three are therefore computed here and stored, never re-derived downstream.

### Angle-integrated results: combine, do not project

Two ways to reduce a set of per-bin extractions to one number, and their **difference is itself a
measurement**:

- **Signal-weighted**: sum the primitives across bins and extract from the totals, giving
  $\sum_i S_i R_i / \sum_i S_i$. This is the *acceptance-weighted* answer -- the weights $S_i$ are
  exactly the non-uniform occupancies the azimuthal efficiency effect produces.
- **Flat-acceptance**: the unweighted bin average $\tfrac1n\sum_i R_i$. Bins hold disjoint candidates
  and are equal width, so this is a plain independent average and its error really is quadrature.

Their difference, stored as `hAEE_*`, is the azimuthal efficiency effect. Neither number alone shows
it. Writing $D = \sum_i (w_i - 1/n) R_i$ with $w_i = S_i/\sum_j S_j$, the $R_i$ are independent and
$\mathrm{Var}(D) = \sum_i (w_i - 1/n)^2\mathrm{Var}(R_i)$; the weights are treated as fixed, which is
safe while the bin yields are far better determined than the $R_i$ themselves.

For the $\phi_\Lambda - \phi_p^*$ extractions the projection route is **disabled outright**
(`IntegralMode::CombinePerBin`). Projecting every angular bin onto the mass axis before extracting
undoes the entire reason for splitting on a variable across which $\langle R\rangle$ changes sign: the
summed numerator sideband becomes a mixture of opposite-sign contributions, and a low-order
polynomial has no business describing it.

### The angle-combined output, and one label worth not misreading

`IntegratedCombined/` holds three labelled histograms rather than the fourteen single-bin ones it
started as. A `TBrowser` lists single-bin objects in whatever order it likes, and the grouping had to
be reconstructed from names.

| Object | Holds |
|---|---|
| `hCombinedSummary` | $\langle R\rangle_{\rm meas}$, $\langle R\rangle_S$, $\langle R\rangle_B$, $\langle R\rangle_S - \langle R\rangle_B$ |
| `hCombinedQA` | the other two differences, and the four "weighted-flat" rows |
| `hCombinedQuality` | purity, significance, signal and background counts, bins used against total |

They are split by **scale**, not by importance. Purity is of order $0.1$ and significance of order
$100$, while every $\langle R\rangle$ here is of order $10^{-2}$: on a shared axis the ring
observables collapse onto zero and nothing is readable.

> **"weighted-flat" is not a different $\langle R\rangle_S$.** It is the same quantity minus its
> flat-acceptance average -- what the number would be if the per-bin counts were ignored when
> integrating. The gap between the two is the acceptance weighting, which is what makes it an AEE
> probe. These rows were once labelled `AEE: <R>_S`, which read as "the $\langle R\rangle_S$ of the
> AEE observable". It is not that.

**What to quote.** $\langle R\rangle_S$ is the observable. $\langle R\rangle_S - \langle R\rangle_B$
is, in principle, a **diagnostic**: its error is propagated correctly, but a contrast is not a polarization. It is
worth watching because $\langle R\rangle_S \approx \langle R\rangle_B$ is the signature of a "signal"
that is really background leaking through. The remaining differences are cross-checks on the
subtraction, and the weighted-flat rows measure acceptance distortion, not polarization.

> A small warning though: if we assume that the background carries the same kind of fake polarization as the signal, but carries no true polarization because it is not composed of true Lambdas (and we assume that the proton daughters of the $\Lambda$'s are not polarized either), then $\langle R\rangle_S - \langle R\rangle_B$ becomes the result we actually want to report!!! After all, that would be equivalent to estimating the fake polarization from combinatorial V0s and then using that to correct the true V0s' polarization measurement! (Similar to Joseph Adams' method from his thesis' section "3.4 Polarization observable")

The flat-acceptance averages themselves live in `IntegratedCombined/NotForPhysics_FlatAcceptance/`,
with the warning in the histogram title so it travels with the object. The folder is deliberately not
called `QA/`: that name is used elsewhere for things that *are* trustworthy for what they claim,
whereas a flat average weights a thin bin exactly like a well-populated one. It answers "what would
this be with uniform acceptance", not "what is it", and it exists to be subtracted.

### Subtract first, then combine
> THIS SECTION IS PARTICULARLY IMPORTANT!

When the proxy-`eta` split is used, each half is extracted separately and the halves are recombined
afterwards. The **order** of subtraction and recombination is not a matter of taste.

Write the assumption explicitly. Within half `i`, the fake polarization `F_i` -- acceptance, AEE, HEE -- is common to signal and background:

$$R_S^i = T_i + F_i \quad (\text{true} + \text{fake}), \qquad R_B^i = F_i \quad (\text{fake only}),$$

so the per-half difference is $D_i = R_S^i - R_B^i = T_i$. **The fake part cancels exactly, inside
each half, with no weighting at all.** A combinatorial pair has no physics polarization; a real
Lambda carries the same detector distortions as one. That is what the subtraction is for.

**Method A, subtract then combine** gives the signal-yield-weighted true polarization and nothing
else:

$$D_A = \frac{S_P T_P + S_N T_N}{S_P + S_N}.$$

**Method B, combine each row then subtract** gives

$$D_B = D_A + \left( \langle F\rangle_S - \langle F\rangle_B \right), \qquad
\text{residual} = f\left[\frac{S_P - S_N}{S_P + S_N} - \frac{B_P - B_N}{B_P + B_N}\right].$$

That residual vanishes only if the halves are perfectly symmetric, **or** the purity is identical in both halves (If it were identical, then we could simply use $N^\Lambda_{\eta_{proxy}>0}$ and $N^\Lambda_{\eta_{proxy}<0}$ as weights instead of $S_P$ and $S_N$). Neither is guaranteed -- different acceptance on each side is precisely why the split exists. And it is multiplied by `f`, the **large** number. On a toy with a true polarization of 0.002 and a fake of 0.030:

| halves | A | B | B - A |
|---|---|---|---|
| symmetric | +0.002000 | +0.002000 | 0 |
| signal 5% asymmetric, background symmetric | +0.002000 | +0.003500 | **+75% of the true value** |
| signal 5% asym., background 8% asym. | +0.002000 | +0.001100 | **-45% of the true value** |

A 5% yield asymmetry between the halves corrupts the answer by most of its own size. That is the "summing two big numbers and getting zero" failure re-entering at the **recombination** step, after it had been successfully kept out of the fit. Method B undoes the benefit of splitting at the very last stage.

So: **subtract within a half, unweighted; combine across halves, signal-yield weighted, quadrature.**

There is an error-side argument too -- `D_B` would need $\mathrm{Cov}(R_S^{\rm comb}, R_B^{\rm comb})$, which is non-zero and is not stored, while `D_A` needs no covariance at any stage. Across halves the candidates are disjoint, so quadrature there is exact.

> This rests on `F` being common to signal and background *within* a half. If the fake polarization acted differently on a real Lambda's decay kinematics than on a combinatorial pair's, neither method would be clean. The `<R>_meas - <R>_B` comparison is one handle on that, and the unsplit-versus-recombined gap another.

> Notice that we make a hypothesis here, but if we assume that all the "fake" polarization is caused by the analysis cuts (DCAtoPV of the daughters, $p_T$ cuts, and all the cuts that were available in the toy model) and efficiency cuts, and assume also that these effects are the same for all V0 structures (be they $\Lambda$'s or just combinatorics), then it is a pretty reasonable hypothesis!

#### Per-row weights, and the closure test

Each row of `hCombinedSummary` is a mean over a **different** population, so each is recombined with
its own weight. Weighting them all by `S` is wrong for most of them:

| row | mean over | weight |
|---|---|---|
| `<R>_meas^FullMassRange` | every candidate, all mass, every angular bin | full-range counts |
| `<R>_meas^PeakWin,AccBins` | peak window, accepted bins only | `T = S + B` |
| `<R>_S` | signal candidates | `S` |
| `<R>_B` | background candidates | `B` |
| `<R>_S - <R>_B` | the true polarization carried by the signal | `S` |

> The first row is the **closure test**. It involves no fit, no mass window and no bin rejection, so recombining the two halves must reproduce `NoEtaSplit` exactly; if it does not, the weights are wrong. The second row need not close (with the first row), and **the gap between rows one and two is precisely what it cost to restrict the mass and to drop the bins that failed extraction**.

### Configuration: one set of numbers, four workflows

Four places perform the same measurement -- per angular bin, angle-integrated, denominator QA, and
the selection cut flow. They used to carry four independently tuned presets, which had drifted apart
on things that are not workflow-specific at all: one fitted raw counts while the others fitted
densities, one kept empty sideband bins, and the sigma limits disagreed. They now share **one**
`SidebandConfig` and differ only in `fallback`, the policy for a mass fit that does not converge,
which is genuinely semantic rather than numerical.

**Failure must be loud.** A zero-filled single-bin histogram is visually indistinguishable from a
genuine measurement of zero. Value histograms are therefore written *only* on success, while
`hExtractionStatus` is written unconditionally, so "the extraction failed" is always distinguishable
from "the extraction never ran". Every failure branch names itself in the log.

### The KappaEff moments

The response coefficient is $\kappa=3\langle uv\rangle/\langle w\rangle$ (see [The longitudinal ring](#the-longitudinal-ring-r_z-useringz)), so its signal-region value needs only $\langle uv\rangle_S$ and $\langle w\rangle_S$. Each is a per-candidate quantity profiled against mass, exactly like $R$, so each goes through **the same integrated extraction** -- same peak, same windows, same sideband model, same error propagation -- with nothing written for it but a folder name and a symbol for the labels:

```
Ring/KappaEff/<Proxy>_Num/hIntegratedRSig_<Proxy>_Num   <-- <u v>_S
Ring/KappaEff/<Proxy>_Den/hIntegratedRSig_<Proxy>_Den   <-- <w>_S, R_z files only
```

The object names are the usual ones, so `hIntegratedRSig_<name>` is $\langle y\rangle_S$ for whatever $y$ was profiled; the titles carry the right symbol. The ratio is taken by the summary, in `Corrections/SignalExtracted/`.

$\langle w\rangle_S$ is extracted for the longitudinal files only (`useRingZ` or `useRingZT` among the `_`-separated tokens of the file name, as everywhere downstream of the consumer). For the full ring $w\equiv1$, so $\langle w\rangle_S=1$ identically and there is nothing to extract; a zero-spread profile would also leave the sideband fit with no errors to weigh. A consumer output that predates `KappaEff/` is reported in one line and skipped.

### Assumptions this rests on

1. Background polarization varies smoothly in invariant mass.
2. No strong mass--observable correlation exists (**must be validated**, not assumed).
3. Sidebands are representative of the background under the peak.

If these fail, the escape route is a simultaneous mass--polarization fit,

$$\text{Numerator}(m) = S(m)\,R_S + B(m)\,R_B, \qquad \text{Denominator}(m) = S(m) + B(m),$$

which avoids sideband extrapolation entirely. The `ResultsCombinedFit/` output directory is
groundwork for exactly that. It is **QA only** and must not be read as a result: the joint fit assumes
a *constant* $\langle R\rangle_B$ across the mass window while the sideband method fits its mass
dependence, so a disagreement between the two may be nothing but that modelling difference.

### V0 selection cut flow

Run once per config, from `AnalysisResults_merged.root` (one directory *above* the consumer output),
into `V0SelectionCutFlow/`. The producer's flow counter is laid out as (and this may need updating if we ever change the counter in the TableProducer, but here goes the current state FYI):

| ROOT bins | Block |
|---|---|
| 1--31 | generic V0 cuts, shared by both mass hypotheses |
| 32--42 | $\Lambda$-specific cuts |
| 43--53 | $\bar\Lambda$-specific cuts |

> **The two hypothesis blocks are not nested in one another.** A candidate goes down one branch or
> the other; only the generic block is a common ancestor. Chaining across the branch boundary would
> break the nesting assumption the retention uncertainties depend on, and reading one hypothesis
> block out of the other species' mass histogram means looking at candidates selected under the wrong
> hypothesis. Each species is processed along its own chain: 1--31 then 32--42, or 1--31 then 43--53.

`kNGenericV0Cuts` and `kNHypothesisCuts` at the top of the file **must** be kept in sync with
`V0SelectionFlowCounter` in the producer task.

---

## `extractDeltaErrors.cxx`

**Step 2**, once per config. Output: `results_DeltaErr/ErrorPropagation_<SUFFIX>.root`.

### Why it exists

The ring observable is a **ratio of sums** over candidates,

$$R = \frac{\sum_i r_i}{\sum_i n_i} \equiv \frac{S_r}{S_n} ,$$

and numerator and denominator are built from the *same* candidates, so they can be strongly correlated.
A standard error of the mean treats them as if they were not, dropping precisely the term that
matters. The consumer stores the five raw accumulators $S_r$, $S_n$, $\sum r_i^2$, $\sum n_i^2$ and
$\sum r_i n_i$ so that the correlation can be restored here, offline.

### The formula, and why the uncentred moments are exact

The delta method for a ratio gives

$$\operatorname{Var}(R) \simeq \frac{1}{S_n^{2}}
\Big[\operatorname{Var}(S_r) + R^{2}\operatorname{Var}(S_n) - 2R\operatorname{Cov}(S_r, S_n)\Big] .$$

`ComputeDeltaError` implements

$$\operatorname{Var}(R) = \frac{1}{S_n^{2}}
\Big[\textstyle\sum_i r_i^{2} + R^{2}\sum_i n_i^{2} - 2R\sum_i r_i n_i\Big],$$

which at first sight looks like it forgot to centre the second moments. It did not. For $N$ iid
candidates the centred quantities are

$$\operatorname{Var}(S_r) = \sum_i r_i^2 - \frac{S_r^2}{N}, \qquad
\operatorname{Var}(S_n) = \sum_i n_i^2 - \frac{S_n^2}{N}, \qquad
\operatorname{Cov}(S_r,S_n) = \sum_i r_i n_i - \frac{S_r S_n}{N},$$

so the terms the implementation omits sum to

$$-\frac{1}{N S_n^{2}}\Big[S_r^{2} + R^{2}S_n^{2} - 2R\,S_r S_n\Big]
= -\frac{\big(S_r - R\,S_n\big)^{2}}{N S_n^{2}} = 0 ,$$

because $S_r - R S_n = 0$ identically, by the definition of $R$. **The uncentred form is not an
approximation of the centred one; the two are algebraically the same number.** Checked numerically on
correlated toy data: the two expressions agree to machine precision, and both land within about 1.5%
of a bootstrap of the ratio.

The only surviving approximation is the delta method itself -- first order in the fluctuations of
$S_r$ and $S_n$ -- which is more than adequate at the statistics involved here.

### What it actually bought

Honestly: **not much.** The delta-method errors come out close to the SEM ones on real data. The
output keeps both side by side (`Ring/DeltaMethod_err/` and `Ring/SEM_method_err/`, plus
`pRingCuts_Delta` and `pRingCuts_SEM` at the top level) precisely so that this can be re-checked
rather than taken on trust. The value is in knowing that the agreement is a result and not an
accident.

Bootstrapping and jackknifing are the natural next additions to this file, but I wouldn't expect too much from them right now.

### Note on the summary histogram

`pRingCuts_Delta` has a single bin: the integrated $\langle R\rangle$ of `Ring/`, labelled like bin 1 of `pRingCuts_SEM` (the label is read from the consumer's `IntegratedCuts/LeadJet/pRingCuts`). The consumer no longer has the per-family event trackers that filled the other three bins. A cut variation is now a configuration of its own, so its Delta Method value is the `pRingCuts_Delta` of that configuration's own output. `pRingCuts_SEM` keeps its four bins, since the consumer still fills `pRingCuts` by hand with the old cut definitions.

---

## `makeCumulativeDCAdauProfile.cxx`

**Step 4**, once per config. Output: `results_CumulativePlots/CumulativeProfiles_<SUFFIX>.root`.

### Why it exists

This is a robustness probe for the **Azimuthal Efficiency Effect (AEE)**: the daughter DCA cuts, combined with the magnetic field, make the reconstruction efficiency depend on $\phi^{*}$, which manufactures a fake polarization signal. If AEE drives what we measure, tightening the minimum DCA cut should move $\langle R\rangle$ systematically. If $\langle R\rangle$ is flat against that cut, the observable is robust against the dominant AEE source.

The consumer books $\langle R\rangle$ differentially in $(\phi^{*}, \mathrm{DCA})$. This macro turns those into **cumulative** profiles, in which bin $j$ holds $\langle R\rangle$ over every candidate with $\mathrm{DCA} >$ the lower edge of bin $j$ -- that is, the value the analysis *would* have measured under that minimum-DCA cut. Reading along the axis is then reading a cut scan.

Three DCA definitions are treated separately, which is what localises the effect: DCA between the V0 daughters, DCA of the proton-like daughter to the PV, and DCA of the pion-like daughter to the PV. Each is additionally split by the sign of $\eta_{\rm jet}$ and of $\eta_{\Lambda}$, since the ring fake signal is known to appear linearly in jet pseudorapidity (maybe a $\tanh\eta_{\text{Jet}}$, but this is very preliminary).

The inputs are the consumer's `FakePolDrivers/PhiStar/DCACorrelations/LeadJet/` objects, booked only with `doFakePolDiagnosticsQA`. A config without them is reported in one line and produces no output file (exit code 0: nothing to do is not a failure).

### Design constraints worth preserving

**Accumulate raw statistics, not means.** The running sums are $\big(N,\ \sum Y,\ \sum Y^2\big)$, written straight into the destination profile's own per-bin storage via `SetBinEntries`, `SetBinContent` and `GetSumw2()->SetAt`. ROOT then derives $\langle R\rangle$ and its error itself. Storing a precomputed mean and error instead would look identical on screen but would break `TBrowser` rebinning, which recombines the underlying statistics.

**Output stays a `TProfile`/`TProfile2D`, never a `TH1F`/`TH2F`.** Same reason.

**Axes are transposed on output**: input is $(\phi^{*}, \mathrm{DCA})$, output is $(\mathrm{DCA}, \phi^{*})$. DCA is the variable being scanned and belongs on $x$; $\phi^{*}$ is supporting information and reads better on $y$.

**`Project3DProfile("yx")` is the correct convention here** -- $y$ vertical, $x$ horizontal -- and has been confirmed against the source histograms. Do not "fix" it to `"xy"`.

> **Adjacent points are not independent.** Cumulative bins are nested by construction: the sample at
> a given minimum-DCA cut contains every sample to its right. The per-point error bars are correct as
> per-point uncertainties, but they must **not** be read as though they supported a point-to-point
> comparison, and a $\chi^2$ against a flat line computed from them would be meaningless. Judge
> flatness from the overall trend, not from the scatter.

**The `All` eta slice is not the plain profile.** The eta axis of the consumer's `TProfile3D`s is `{2, -0.9, 0.9}`, and the projection excludes its under- and overflow. The `All` slice therefore drops the candidates with $\lvert\eta\rvert \geq 0.9$ (the jets in particular can sit beyond it), while the plain $(\phi^{*}, \mathrm{DCA})$ profile keeps them.

### Output

Names follow the consumer convention: dimension prefix, then the quantity (`RingObservable` for $\langle R\rangle$, `Counts` for entries), then `<X>Vs<Y>`, with `Cumul` marking the cumulative versions. `<DCA>` is `DCAdau`, `DCAProLike` or `DCAPiLike`, and the eta slices add `_<Split><Slice>`, with `<Split>` = `ProxyEta` (the leading jet, as every title says) or `EtaLambda`, and `<Slice>` = `All`, `Neg` or `Pos`.

| Folder | Objects |
|---|---|
| `Cumulative_Counts/` | `h2dCumulCountsMin<DCA>VsPhiStar` |
| `Cumulative_2D/` | `p2dCumulRingObservableMin<DCA>VsPhiStar[_<Split><Slice>]` |
| `Cumulative_1D/` | `pCumulRingObservableMin<DCA>[_<Split><Slice>]` ($\phi^{*}$-integrated) |
| `Comparison_Canvases/` | 11 canvases: `cCumulRingObservable_AllDCA` (all three DCA types, $\phi^{*}$-integrated), `cCumulRingObservable_<DCA>_<Split>Split` (six, one per DCA type and eta classifier) and `cCumulRingObservable_AllDCA_<Split>{Pos,Neg}` (four fixed hemispheres, all three DCA types) |

---

## `auxiliaryPerConfigPlots.cxx`

**Step 5**, once per config. Output: `results_AuxPerConfig/AuxiliaryPerConfigPlots_<SUFFIX>.root`.

The general home for **per-config derivative plots** -- anything cheap to build from a finished `ConsumerResults_*.root` that does not belong inside the O2Physics consumer and does not need cross-config aggregation. It is deliberately not scoped to one quantity; new sections are expected (see the `ADD MORE POST-PROCESSING SECTIONS HERE` marker in `main()`).

It reads the consumer's `Ring/` folder (one subfolder per proxy, all with the same layout and object names), `RawPolarization/PolMaps/`, and, when they are booked, `RzDiagnostics/<Proxy>/` and `FakePolDrivers/PhiAEE/<Proxy>/`. The paths are built from three constants (`kRingDir`, `kPolMapsDir`, `kProxyFolders`). A missing `Ring/` exits with `1`. Nothing downstream reads this macro's output, so its object and canvas names carry no folder or family suffix.

### Coordinate systems used by the polarization maps

The consumer books the polarization maps in **three** rotated frames, under `RawPolarization/PolMaps/<frame>/`. They are not competing definitions of the same picture: each answers a question the others cannot, and two of them are *not* vector fields at all. This subsection is the reference for why.

Throughout, $\vec p^{\,*}$ is the unit vector along the proton-like daughter's momentum boosted into the $\Lambda$ rest frame, still expressed in **lab Cartesian axes** (a pure boost does not rotate the axes). $\vec P^{*} = (3/\alpha)\,\vec p^{\,*}$ is what the profiles actually hold. $\hat p_\Lambda$ is the unit vector along the $\Lambda$ **lab momentum**, $\hat t$ the jet direction, and

$$\Phi_{AEE} \equiv \phi_{\Lambda} - \phi^{*}_{p}$$

is the azimuthal-efficiency angle (`deltaPhiLambdaProtonStar` in the consumer).

#### The one rule that decides whether to rotate

Every rotated frame here is built from vectors reconstructed per candidate, so the binned plane is invariant under some group of lab rotations. **Any polarization component drawn on that plane must be invariant under the same group, or it averages to zero bin by bin.**

The lab azimuth of an event is random, so the relevant group always contains rotations about $\hat z$. That single observation settles every design question below:

- Components expressed in **lab** axes are *not* $z$-rotation invariant. Overlaying them on a rotated plane gives an arrow field consistent with zero, whose residual measures only the detector's azimuthal non-uniformity.
- Components expressed in the **rotated** axes *are* invariant -- but if the frame was built out of the polarization itself, they are invariant *trivially*, because the rotation froze them.

So: **rotate when the new frame is built from vectors independent of $\vec P^{*}$; do not when the frame is built from $\vec P^{*}$.**

| Frame | $\hat x$ along | Built from | What it is for |
|---|---|---|---|
| `Lab` | detector $x$ | -- | the detector-frame picture, unchanged |
| `Aee` | $\Phi_{AEE} = 0$, i.e. $\vec p^{\,*}_{T}$ | the proton | acceptance maps (**scalars only**) |
| `PrimeV0` | $\vec p^{\,\Lambda}_{T}$ | the $\Lambda$ | the $\Lambda$ production plane (vector field) |
| `PrimeJet` | beam, orthogonalised against the jet | jet + beam | the ring measurement (vector field) |

#### `Aee` -- and why it carries no arrows

The rotation is by $-\phi^{*}_{p}$ about $\hat z$, so that $\hat x_{AEE}$ is the transverse direction of the rest-frame proton. The plane is then polar in disguise: **radius is $p_T^{\Lambda}$ and azimuth is $\Phi_{AEE}$.** The counts map on it is the azimuthal efficiency modulation, resolved in $p_T$ -- the AEE, drawn directly.

But $\hat x_{AEE}$ is aligned with the transverse polarization *by construction*. With $\hat y_{AEE} = \hat z \times \hat x_{AEE} = (-\sin\phi^{*}_{p},\ \cos\phi^{*}_{p},\ 0)$,

$$\vec p^{\,*}\cdot\hat y_{AEE} = p^{*}_{T}\big(-\cos\phi^{*}_{p}\sin\phi^{*}_{p} + \sin\phi^{*}_{p}\cos\phi^{*}_{p}\big) = 0 \quad \text{identically,}$$

so in this frame the polarization is exactly

$$\big(P^{*}_{x'},\ P^{*}_{y'},\ P^{*}_{z'}\big) = \big(|\vec p^{\,*}_{T}|,\ 0,\ P^{*}_{z}\big) \;\propto\; \big(\sin\theta^{*},\ 0,\ \cos\theta^{*}\big),$$

with $\theta^{*}$ measured from the **beam** -- which is the axis $\vec B$ lies along, hence the AEE-relevant one. Every arrow would point along $+\hat x_{AEE}$ with the same frozen direction; only the length would vary.

Leaving the components *unrotated* does not rescue it either: the bin coordinates are $z$-rotation invariant while $P^{*}_x$ and $P^{*}_y$ are not, so both average to zero.

The general statement, which no choice of $\hat x$ escapes: **the transverse plane has one angular degree of freedom, and $\Phi_{AEE}$ already spends it.** Any transverse vector built from $\{\hat p_{\Lambda,T},\ \vec p^{\,*}_T,\ \hat z\}$ has an azimuth that is a fixed function of $\Phi_{AEE}$, in any frame.

What survives is not nothing. $\langle\sin\theta^{*}\rangle$ and $\langle\cos\theta^{*}\rangle$ per $(p_T, \Phi_{AEE})$ bin are the first two moments of the rest-frame polar-angle acceptance in that bin. For a perfect, isotropic detector $\langle\sin\theta^{*}\rangle = \pi/4 \approx 0.785$ and $\langle\cos\theta^{*}\rangle = 0$, both flat; every deviation is acceptance sculpting. Together with the counts map that is a complete low-order characterisation, which is exactly what this family books.

#### `PrimeV0` -- the $\Lambda$ production plane

The rotation is by $-\phi_{\Lambda}$, so $\hat x_{V0}$ is the $\Lambda$'s own transverse direction and $\hat y_{V0} = \hat z \times \hat x_{V0}$. The components are

$$P^{*}_{x'V0} = p^{*}_{T}\cos\Phi_{AEE}, \qquad P^{*}_{y'V0} = -\,p^{*}_{T}\sin\Phi_{AEE}, \qquad P^{*}_{z} \ \text{unchanged}.$$

Two things make this frame worth having.

**First**, $\hat y_{V0} = \widehat{\hat z \times \hat p_{\Lambda}}$ is the ring observable's normal with the **beam substituted for the jet**. So

$$\langle P^{*}_{y'V0}\rangle \;=\; \langle R\rangle \ \text{computed with}\ \hat z\ \text{as the jet proxy},$$

identically, not approximately. That is a control observable of the same kind as the leading-particle and mixed-event proxies: it carries no jet-correlated ring signal, but the full AEE bias. It costs two multiplications.

**Second**, $(p_z,\ p_T)$ *is* the production plane, and $\hat z$ and $\hat x_{V0}$ are its own in-plane unit vectors. Axes and arrows therefore share one basis, with no mixed-frame comparison hiding anywhere:

| | |
|---|---|
| horizontal axis | $p_z^{\Lambda}$, in-plane, along $\hat z$ |
| vertical axis | $p_T^{\Lambda} \ge 0$, in-plane, along $\hat x_{V0}$ |
| arrows | $(\langle P^{*}_z\rangle,\ \langle P^{*}_{x'V0}\rangle)$ |
| COLZ | $\langle P^{*}_{y'V0}\rangle$, out of plane |

#### `PrimeJet` -- the jet frame

$\hat z_{Jet} = \hat t$, and $\hat x_{Jet}$ is the beam direction **orthogonalised against the jet**. With $t_z = \hat t\cdot\hat z$ and $t_T \equiv \sqrt{1-t_z^{2}} = 1/\cosh\eta_{jet}$:

$$\hat z_{Jet} = \hat t, \qquad \hat x_{Jet} = \frac{\hat z - t_z\,\hat t}{t_T}, \qquad \hat y_{Jet} = \hat z_{Jet}\times\hat x_{Jet} = \frac{\hat t \times \hat z}{t_T},$$

giving, for any vector $\vec v$,

$$v_{z'} = \vec v\cdot\hat t, \qquad v_{x'} = \frac{v_z - t_z\,v_{z'}}{t_T}, \qquad v_{y'} = \frac{v_x t_y - v_y t_x}{t_T}.$$

$t_z$ and $1/t_T$ depend only on the jet, so the consumer resolves them **once per collision**, right after `applyProxyDistortion()` (which rewrites `leadingJetUnitVec` in place -- computing the basis before it would use the undistorted jet). The same rotation is applied to $\vec p^{\,*}$ and to $\vec p^{\,\Lambda}$.

**Why the orthogonalisation is not optional.** The naive triad $\{\hat z,\ \hat t\times\hat z,\ \hat t\}$ fails twice: $\hat z\cdot\hat t = \tanh\eta_{jet} \neq 0$ for any jet off midrapidity, and $|\hat t\times\hat z| = 1/\cosh\eta_{jet} \neq 1$. The second is only a normalisation; the first is structural. With $\hat x = \hat z$ the "plane transverse to the jet" is tilted by $\tanh\eta_{jet}$ *along* the jet, so the projection is skewed by an amount correlated with the jet kinematics, which would smear the ring pattern in an $\eta_{jet}$-dependent way. Note that $\hat y_{Jet}$ comes out in the same direction either way -- only $\hat x_{Jet}$ actually changes -- and the whole construction reduces to the naive one at $\eta_{jet}=0$.

**No sign ambiguity.** A frame axis fixed by an arbitrary algorithmic choice would average $\langle P^{*}_{x'}\rangle$ to zero. That does not happen here:

$$\hat x_{Jet}\cdot\hat z = \frac{1-t_z^{2}}{t_T} = t_T > 0 \quad\text{always},$$

and $\hat x_{Jet}$ is a smooth, branch-free function of $\hat t$ alone. It is the unique unit vector perpendicular to the jet, lying in the beam-jet plane, on the $+\hat z$ side. The only degeneracy is $t_T \to 0$, a jet exactly along the beam, where the beam-jet plane does not exist; unreachable for the $|\eta_{jet}|$ the jet finder accepts, and guarded anyway.

### The ring observable *is* the azimuthal component of the jet-frame arrows

This is the reason the $(x'_{Jet},\ y'_{Jet})$ panel is the headline plot.

In the jet frame $\hat t = \hat z'$, so $\widehat{\hat t\times\hat p_\Lambda}$, the ring normal, is the azimuthal unit vector $(-\sin\phi',\ \cos\phi',\ 0)$ with $\phi'$ the azimuth of $\hat p_\Lambda$ in the jet frame. Therefore

$$R \;=\; -P^{*}_{x'}\sin\phi' + P^{*}_{y'}\cos\phi' \;=\; P^{*}_{\phi'}.$$

Consequences worth internalising:

- A genuine ring signal appears as arrows **circulating** about the origin. A radial or divergent pattern is something else entirely.
- The radius of that plane is $|\vec p_{\Lambda}|\sin\Delta\theta_{jet}$ -- literally the radius of the ring.
- It is a **bin-by-bin closure test**: the tangential projection of the drawn arrows must reproduce `p2dRingObservableVsPxPyPrimeJet`, up to binning effects.

### Parity relations, and which ones are supposed to break

Momenta are polar vectors, $\vec P^{*}$ is axial, and $\vec B = B\hat z$ is axial too. Mirror symmetries therefore relate the maps to themselves for free -- and, crucially, the magnetic field breaks exactly one of the two, which is what makes the pair diagnostic.

#### Mirror through the beam-jet plane ($M_1$, the $x'z'$ plane)

The jet frame is invariant under it. For a parity-conserving production mechanism and an $M_1$-symmetric acceptance:

$$\langle P_{x'}\rangle,\ \langle P_{z'}\rangle \ \text{odd in } p_{y'}; \qquad \langle P_{y'}\rangle,\ \langle R\rangle \ \text{even in } p_{y'}.$$

$\vec B$ lies **in** this mirror plane and is axial, so $M_1$ flips it. **This relation is designed to break**: a violation is a magnetic-field-induced bias, which is the thing the AEE study is hunting.

#### Mirror through $z=0$ ($M_z$)

Here the frame does not simply follow the mirror. Working it through: $\hat z'_{img} = M_z\hat z'$ and $\hat y'_{img} = M_z\hat y'$, but $\hat x'_{img} = -M_z\hat x'$, because the definition always points beam-ward while the mirror image of $+\hat z$ is $-\hat z$. The result is

$$\langle P_{x'}\rangle \ \text{even in } p_{x'}; \qquad \langle P_{y'}\rangle,\ \langle P_{z'}\rangle \ \text{odd in } p_{x'}; \qquad \langle R\rangle \ \text{even in } p_{x'}.$$

$\vec B$ is **normal** to this mirror plane and axial, so $M_z$ preserves it. This relation is broken only by genuine detector $z$-asymmetry or collision-system asymmetry, neither of which applies to O--O in the central barrel. **This one should simply hold**, and a violation means something is wrong with the machinery, not with the physics.

So $\langle R\rangle$ is even under both: the ring map should be symmetric about **both** axes of the $(x',y')$ panel. Free closure test on the headline plot, nothing extra to book.

#### In the production plane (`PrimeV0`)

Take $M_{\Lambda}$, the mirror through the $\Lambda$ production plane. It leaves $\vec p_{\Lambda}$ alone and sends $\Phi_{AEE}\to-\Phi_{AEE}$. At fixed $(p_z, p_T)$ we integrate over $\Phi_{AEE}$, so

$$\langle P^{*}_{x'V0}\rangle = \langle P^{*}_{z}\rangle = 0, \qquad \langle P^{*}_{y'V0}\rangle \ \text{unconstrained}.$$

This is the Basel-convention statement: a parity-conserving single-spin polarization must be normal to the production plane. **The arrows in that panel must vanish identically**, so any non-zero arrow field there is B-induced bias -- the cleanest pure null test in the whole set. The COLZ is *not* a null: $\langle P^{*}_{y'V0}\rangle$ is allowed by parity and is the classic transverse $\Lambda$ polarization normal to the production plane.

#### On the AEE planes

Differential in $\Phi_{AEE}$, so parity forces a symmetry rather than a vanishing:

$$\text{counts},\ \langle\sin\theta^{*}\rangle \ \text{even in } \Phi_{AEE}; \qquad \langle\cos\theta^{*}\rangle \ \text{odd in } \Phi_{AEE}.$$

Note this corrects a natural but wrong expectation: the null for the $\langle P^{*}_z\rangle$ map is **odd in $\Phi_{AEE}$**, not flat -- it integrates to zero rather than being zero everywhere. And it gives a quantitative prescription:

$$\text{AEE} \;\equiv\; \text{the odd-in-}\Phi_{AEE}\text{ component of the counts map.}$$

Folding the map about $\Phi_{AEE}=0$ leaves an antisymmetric residue that *is* the effect, isolated from acceptance that is merely non-uniform for geometric reasons. See Section 5.

### Section 1 -- polarization vector fields

$\langle \vec{P}^{*}\rangle$ drawn over momentum planes, in the same visual language as the Helicity Efficiency Toy Model's plotter ["PhD_codes/ToyModels/plotHelicityEfficiency.cxx"](../ToyModels/plotHelicityEfficiency.cxx), so that real data and toy model can be compared by eye.

One canvas per coordinate system.

**`cVectorFieldLab`** -- read from `RawPolarization/PolMaps/Lab/`:

| Panel | COLZ background | Arrows |
|---|---|---|
| X--Y plane | $\langle P^{*}_z\rangle$ | $(\langle P^{*}_x\rangle,\ \langle P^{*}_y\rangle)$ |
| Z--X plane | $\langle P^{*}_y\rangle$ | $(\langle P^{*}_z\rangle,\ \langle P^{*}_x\rangle)$ |
| Y--Z plane | $\langle P^{*}_x\rangle$ | $(\langle P^{*}_y\rangle,\ \langle P^{*}_z\rangle)$ |

**`cVectorFieldPrimeJet`** -- read from `RawPolarization/PolMaps/PrimeJet/`, the same three planes in primed components. The X'--Y' panel is the measurement itself (see above).

**`cVectorFieldPrimeV0`** -- read from `RawPolarization/PolMaps/PrimeV0/`: the production-plane panel described above, plus its counts map.

Arrows are **block-averaged** over `arrowBlockSize` x `arrowBlockSize` tiles of the underlying `TProfile2D`, because one arrow per histogram bin is unreadable (and too unstable in error!). Bins below `minEntries` are excluded from the tile average rather than diluting it.

Arrow *length* is normalised to a **percentile** of the tile-magnitude distribution (95th by default) rather than to the maximum: a single noisy tile would otherwise set the scale and shrink every real arrow to nothing. Lengths are then capped at that reference, so an outlier shows up as a full-length arrow instead of one running off the pad, and the reference magnitude is printed on the panel so the scale never has to be guessed.

The COLZ range is symmetric about zero, so the sign of the out-of-plane component reads directly from the colour.

#### The axis-aspect correction, and the bug it fixes

The arrow direction $(b_x, b_y)$ lives in **polarization-component space**, where both components carry the same units, so the drawn angle is meaningful. The arrow tip, however, is placed in **data coordinates**. Displacing by the same number of data units along both axes only renders the correct angle when both axes map the same number of data units per pixel -- and they generally do not.

`DrawVectorFieldPanel()` therefore now converts the vertical displacement through the pad's pixel geometry,

$$\text{aspect} = \frac{y_{\text{range}}/H_{\text{px}}}{x_{\text{range}}/W_{\text{px}}}, \qquad y_2 = y_c + \frac{b_y}{|\vec b|}\,\ell\,\cdot\,\text{aspect},$$

so the arrow has a fixed pixel *length* and the true polarization *angle* on screen. $W_{\text{px}}$ and $H_{\text{px}}$ are the frame extents, i.e. the pad size times the margin-free fractions; `gPad->Update()` must have run first.

This was a genuine, silent bug. With $p_z$ spanning $[-4,4]$ against $p_x$ spanning $[-3,3]$ on a non-square pad, a 45-degree polarization drew at roughly 34 degrees. Every non-square panel ever produced was systematically misread, and since the whole point of these panels is reading directions off the page, that mattered. `aspect = 1` recovers the old behaviour exactly, which is what a square panel with equal ranges would give anyway, so the X--Y panels are unaffected.

Relatedly, all rotated-frame momentum axes now share `axisLambdaPRot`, and `axisLambdaPtRot` is binned at 0.2 GeV/c to match `axisLambdaPz`, so the panels are isotropic in the first place rather than relying on the correction to rescue them.

#### On the out-of-plane sign convention

Every vector-field canvas uses the three **cyclic** planes, read as an ordered pair (horizontal, vertical):

$$(x,y) \to +\hat z, \qquad (y,z) \to +\hat x, \qquad (z,x) \to +\hat y.$$

All three are right-handed by construction, so one rule holds on every panel without exception: **a positive colour points out of the page, toward the reader.** No sign is flipped anywhere in the plotting code -- each COLZ is the raw booked profile -- and the price is only cosmetic: $p_z$ is horizontal on one panel and vertical on another.

The convention lives in the consumer's booking (`_vsPyPz`, `_vsPyAeePz`, `_vsPyPzPrimeJet`), not here. Anyone adding a plane should keep it: a non-cyclic pair such as $(z,y)$ has out-of-plane direction $-\hat x$, and would silently invert the reading of that one panel.

**What to check when adding a vector panel:** the arrow's horizontal component must be the profile of the *horizontal* axis. On a $(y,z)$ panel that is $\langle P^{*}_y\rangle$, not $\langle P^{*}_z\rangle$; carrying over the $(z,x)$ ordering by habit transposes the whole field about the diagonal, and a transposed field still looks plausible. The three component letters of `(hA, hB, hC)` must form a cyclic triple.

### Section 2 -- ring-observable 2D maps

$\langle R\rangle$ over the momentum planes. No arrow overlay: the ring observable is already one scalar per candidate, so the COLZ background *is* the whole result. No arrows here!

$R$ is a scalar and invariant under every rotation above, so **only the binning plane changes** between these canvases -- nothing is recomputed:

| Canvas | Planes |
|---|---|
| `cRingObservable2D` | lab: X--Y, Z--X, Y--Z |
| `cRingObservableAee2D` | Aee: $(x_{AEE}, y_{AEE})$, $(z, x_{AEE})$, $(y_{AEE}, z)$ |
| `cRingObservablePrimeJet2D` | jet frame: X'--Y', Z'--X', Y'--Z' |
| `cRingObservableLeadP2D` | lab, leading-particle proxy |

### Section 3 -- AEE acceptance maps

Three canvases, one per Aee plane, each holding candidate counts, $\langle P^{*}_{T}\rangle$ and $\langle P^{*}_{z}\rangle$. The counts panel of `cAeeMapsXY` is the headline: radius $p_T^{\Lambda}$, azimuth $\Phi_{AEE}$, so any azimuthal structure there is the azimuthal efficiency modulation resolved in $p_T$.

Counts are drawn one-sided (floor pinned at zero) rather than with the diverging symmetric range used for the polarization maps: they are a one-sided quantity, and the symmetric treatment would waste half the palette and put the empty regions in mid-scale.

### Section 4 -- candidate counts

`cCountsLab` and `cCountsPrimeJet`, three planes each. Plain occupancy, useful as the denominator behind every map above and as the first place a detector hole shows up.

### Section 5 -- AEE fold

The parity relations above say what each Aee map must look like under $\Phi_{AEE}\to-\Phi_{AEE}$. On the $(x_{AEE}, y_{AEE})$ plane that reflection is simply $y_{AEE}\to-y_{AEE}$, so the fold is a pairing of bin $i_y$ with bin $N+1-i_y$. `cAeeFold` puts the effect and its three parity nulls side by side:

| Panel | Content | Expectation |
|---|---|---|
| 1 | $\mathcal{A} = \dfrac{N(x,y)-N(x,-y)}{N(x,y)+N(x,-y)}$ | **the AEE itself**; non-zero if present |
| 2 | odd part of $\langle P^{*}_{T}\rangle$ | null: $\langle\sin\theta^{*}\rangle$ is even |
| 3 | even part of $\langle P^{*}_{z}\rangle$ | null: $\langle\cos\theta^{*}\rangle$ is odd |
| 4 | odd part of $\langle R\rangle$ | null: $R$ is even |

The folded histograms are written next to the canvas, so the asymmetry can be projected or integrated downstream rather than only looked at.

**Design constraints worth preserving:**

- **The counts are folded into a normalised asymmetry, not a raw difference.** $\mathcal{A}$ is dimensionless, bounded in $[-1,1]$, reads directly as a fractional efficiency modulation, and for independent Poisson counts has the exact variance $\sigma^{2}_{\mathcal{A}} = 4ab/(a+b)^{3}$.
- **The profile folds need *both* partners populated.** A pair enters only if both bins clear `minEntries`. A half-populated pair would otherwise masquerade as a parity violation -- precisely the failure mode this canvas exists to detect.
- **The output fills the full plane.** It is antisymmetric (or symmetric) by construction, so drawing both halves makes that manifest by eye, at the cost of some redundancy.
- **The axis is checked, not assumed.** Folding needs the vertical axis symmetric about zero with an even bin count. `axisLambdaPRot` qualifies, but it is a `ConfigurableAxis`, so `HasFoldableYAxis()` verifies it at runtime and skips the canvas with a message otherwise.

**What to check:** panels 2--4 are nulls only for a mirror-symmetric setup, and the magnetic field that produces panel 1 is exactly what breaks that mirror. Read the four together; a residue in a null is not automatically a bug.

### Direction cosines, and why the kernel uses them

Sections 6 and 7 bin in direction cosines rather than in pseudorapidity or angle. For pseudorapidity the identity

$$\tanh\eta = \cos\theta$$

is exact, so the $z$ component of any unit vector already *is* $\tanh\eta$. The consumer reads them straight off the vectors it already builds -- `jetZ` $= \hat t_z$, `leadPZ` $= \hat t^{\,\rm LeadP}_z$, `lambdaZ` $= (\hat p_\Lambda)_z$ -- with no transcendental evaluated anywhere. Throughout, $t_z$ is the reference-axis direction cosine and $\lambda_z = \cos\theta_\Lambda$, with $\lambda_T = \sin\theta_\Lambda = \sqrt{1-\lambda_z^{2}}$.

Three further reasons make $\cos\Delta\theta_{jet}$, rather than $\Delta\theta_{jet}$, the right binning variable: the kernel's numerator is linear in it; it is the flat variable of the phase space, which keeps the occupancy even across bins; and it turns the $\Delta\theta\leftrightarrow\pi-\Delta\theta$ pairing into a plain fold about zero.

### Section 6 -- ring projection kernel

> In an $R_z$ file, Sections 6 to 8 are null tests: see [The longitudinal ring](#the-longitudinal-ring-r_z-useringz).

Sections 6 to 8 rest on the geometry derived in full in the ring-geometry note (`18 - RingSymmetriesAndTanh.pdf`). This section summarises what the code relies on, and nothing more; every statement below is proved there.

#### The kernel

Notation: $t_z$ is the reference-axis direction cosine (`jetZ` or `leadPZ`, accordingly), $\lambda_z=\cos\theta_\Lambda$ (`lambdaZ`), $\lambda_T=\sin\theta_\Lambda$, and $c=\cos\Delta\theta$. Since $\tanh\eta=\cos\theta$ exactly, $t_z=\tanh\eta_t$ and $\lambda_z=\tanh\eta_\Lambda$.

After an exact average over the decay, the mean ring at fixed kinematics is the projection $\vec P_{\rm meas}\cdot\hat n$ of one effective polarization vector, for *any* acceptance. Decomposing $\vec P_{\rm meas}$ in the $\Lambda$'s local triad $(\hat p_\Lambda,\ \hat\theta,\ \hat\varphi)$, with $\hat\varphi=\widehat{\hat z\times\hat p_\Lambda}$ (the `PrimeV0` frame's $\hat y_{V0}$) and $\hat\theta=\hat\varphi\times\hat p_\Lambda$, gives, exactly and configuration by configuration,

$$\langle R\rangle \;=\; P_\varphi\cos\chi \;+\; P_\theta\sin\chi, \qquad \cos\chi \;=\; \frac{t_z-\lambda_z c}{\lambda_T\sqrt{1-c^{2}}},$$

where $\chi$ is the bearing of the reference axis as seen from the $\Lambda$, with the beam as north. $\cos\chi$ is the spherical law of cosines, and it is the origin of every $\tanh\eta_{\rm jet}$ in the ring. The sign of $\sin\chi$ records on which side of the $\Lambda$'s meridian the reference axis lies (the proxy side).

Three structural facts follow, all properties of the projection rather than of any dataset:

- **The helicity component never enters.** $\hat p_\Lambda\perp\hat n$ identically.
- **$p_T^\Lambda$ never enters the geometry.** $\hat n$ is built from unit vectors only.
- **$P_\theta$ enters only through the branch sign.** In a cell of fixed $(t_z,\lambda_z,c)$, $|\sin\chi|$ is fixed and only its sign varies, so $P_\theta$ contributes $|\sin\chi|\langle\sigma P_\theta\rangle$. It drops out only if the polarization does not know where the reference axis is *and* the two branches are equally populated. A genuine ring puts part of its signal into $P_\theta$, so this term is not negligible in general.

**At fixed $\lambda_z$**, for an efficiency that does not know where the reference axis is and balanced branches, the kernel is exactly affine in $t_z$:

$$\langle R\rangle \;=\; \bar P_\varphi(\lambda_z)\,\frac{t_z-\lambda_z c}{\lambda_T\sqrt{1-c^{2}}}.$$

This is what Section 7 uses.

**Integrated over $\lambda_z$** -- which is what the 2D profile does -- the $P_\varphi$ term still reduces exactly to two moments,

$$\langle R\rangle(c,t_z) \;=\; \frac{M_0\,t_z-M_1\,c}{\sqrt{1-c^{2}}} \;+\; (\text{branch term}) \;+\; S, \qquad M_0=\big\langle P_\varphi\cosh\eta_\Lambda\big\rangle_{c,t_z},\quad M_1=\big\langle P_\varphi\sinh\eta_\Lambda\big\rangle_{c,t_z},$$

but the moments are **cell-local**: averages over the $\Lambda$s in that $(c,t_z)$ bin. They vary across the surface even for a constant $P_\varphi$ and a perfectly symmetric detector, because at fixed $(c,t_z)$ a $\Lambda$ enters with phase-space weight $1/\sqrt{G}$, where $G$ is the Gram determinant of beam, reference axis and $\Lambda$ -- and $G$ depends on $t_z$. Two consequences:

- the 2D surface is not exactly affine in $t_z$;
- $M_1$ has a purely geometric part, odd in $t_z$ and in $c$, which vanishes at $t_z=0$ and at $c=0$. A non-zero $M_1$ is therefore not by itself a detector asymmetry. Its value at $t_z=0$, where the geometric part vanishes, can come from an $\eta_\Lambda$-asymmetric yield, an $\eta_\Lambda$-asymmetric acceptance, or a genuine polarization normal to the production plane ($P_N$, odd in $\eta_\Lambda$) -- and only the first two are detector effects.

#### Input

Booked by the consumer under `Ring/LeadJet/RingKernel/` and `Ring/LeadP/RingKernel/`, with the same names in both folders, and filled for every V0 paired with that proxy:

| Histogram | Axes (LeadJet) | Axes (LeadP) |
|---|---|---|
| `p2dRingObservableCosDeltaThetaVsProxyZ` | `axisCosTheta` x `axisJetZ` | `axisCosTheta` x `axisLeadPZ` |
| `h2dCountsCosDeltaThetaVsProxyZ` | same | same |
| `p3dRingObservableCosDeltaThetaVsProxyZVsLambdaZ` | `axisCosThetaCoarse` x `axisJetZ` x `axisLambdaZ` | `axisCosThetaCoarse` x `axisLeadPZ` x `axisLambdaZ` |

The two proxy axes differ on purpose. FastJet at $R = 0.4$ inside $|\eta| < 0.9$ confines jets to $|\eta| < 0.5$, i.e. $|t_z| \le \tanh 0.5$; leading particles reach $|\eta| < 0.9$. `axisJetZ` and `axisLeadPZ` follow each proxy's fiducial range rather than wasting bins on structurally empty space. `axisProxyZ` keeps the older full-range binning for `FakePolDrivers/ProxyZ/LeadJet/pRingVsProxyZ`. Every axis used by Sections 7 and 8 must be symmetric about zero with an even bin count; both sections verify this at runtime.

The consumer only books and fills these. **All fitting happens here**, per the ALICE convention that no post-processing lives in an O2Physics task.

#### What Section 6 does

`FitRingKernelSlices()` groups `cosRebin` bins of $\cos\Delta\theta$, collapses each group into a $t_z$ profile with `ProfileY`, and fits a straight line. Because the moments depend on $t_z$, the slope is not $M_0/\sin\Delta\theta$ but

$$\text{slope}\times\sin\Delta\theta \;=\; M_0 \;+\; t_z\,\frac{\partial M_0}{\partial t_z} \;-\; c\,\frac{\partial M_1}{\partial t_z} \;+\; (\text{branch term}),$$

and since the geometric $M_1$ is odd in $c$, the correction $-c\,\partial M_1/\partial t_z$ is **even** in $c$. The fit range in $t_z$ is symmetric about zero, so the intercept is the value at $t_z=0$, where the geometric $M_1$ vanishes.

`cRingKernel` shows three panels:

| Panel | Content | Prediction |
|---|---|---|
| 1 | $\langle R\rangle$ over $(\cos\Delta\theta,\ t_z)$, leading jet | a tilted surface, steepening toward $\vert\cos\Delta\theta\vert\to1$ |
| 2 | slope $\times\sin\Delta\theta$, jet and leading particle overlaid | **a bowl**, even in $\cos\Delta\theta$, with its minimum at $\cos\Delta\theta=0$ close to $M_0$ |
| 3 | intercept $\times\sin\Delta\theta$ | $-M_1(0,c)\,c+S(c)\sin\Delta\theta$: odd in $\cos\Delta\theta$ whenever $S=0$ |

The dashed lines on panels 2 and 3 mark each proxy's **fully allowed window**, $|\cos\Delta\theta|\le-\cos(\vartheta_t+\vartheta_\Lambda)$, with $\vartheta$ the smallest polar angle in each acceptance. Inside it no $\Lambda$ in the acceptance is kinematically excluded; outside it, kinematic truncation steepens the bowl further, in a way that depends on how the bins sample the edge of the domain, and no simple shape should be expected there. The acceptance edges are read off the 3D profile's own occupancy -- conservatively, at the outer edge of the outermost populated bin -- so the window follows whatever the consumer actually accepted instead of repeating its cuts here.

Per-slice fit canvases go to `RingKernel_Canvases/Fits/`, and the four `TGraphErrors` are written alongside for downstream use.

**Design constraints worth preserving:**

- **A straight-line fit, with no Minos.** At fixed $\cos\Delta\theta$ the model is a line in $t_z$ (exactly so at fixed $\lambda_z$), so there is no model choice to make. The $\tanh$ fits in `auxiliarySummaryPlots.cxx` need Minos because their two parameters collapse onto a curved valley at small argument; a line has no such valley, and with a $t_z$ axis symmetric about zero the slope and intercept are nearly uncorrelated. Chi-squared is the right method, since the bins are means carrying SEM errors, not Poisson counts.
- **Do not fit a $\tanh$ here.** The $\tanh$ shape is what the $t_z$-linear kernel turns into *after* integrating over $\Delta\theta$ and the $\eta_\Lambda$ distribution. Fitting it to this surface would fit a consequence of the model instead of the model.
- **Panel 2 is not a flatness test.** The bowl is geometry, present for a constant $P_\varphi$ and a perfect detector. What *is* informative is its symmetry about $\cos\Delta\theta=0$.
- **$M_1$ is not separated from $S$ here.** Doing so by parity in $\cos\Delta\theta$ would need $S$ to be even about $\cos\Delta\theta=0$, which nothing guarantees -- the recoil jet sits near $\pi-\Delta\theta$. Section 8 performs the separation properly, at fixed $\lambda_z$, where it is exact.

Defaults (`cosRebin = 5`, `maxAbsCos = 0.95`, `minEntries = 200`) are parameters of `MakeRingKernelCanvas()`. The $|\cos\Delta\theta|$ ceiling exists because the kernel diverges as $1/\sin\Delta\theta$ there, and the acceptance has already emptied those bins.

**What to check:**

- Panel 2 symmetric about $\cos\Delta\theta=0$. An odd component points at a near-side correlation between reference axis and $\Lambda$, or at an efficiency that knows where the reference axis is.
- The minimum of panel 2 against Section 7's $M_0$. They should be close but need not be equal: the minimum is the cell-local $M_0$ at $(c,t_z)\approx(0,0)$, weighted by the phase-space Jacobian there, while Section 7's is a sample-wide average. The exact comparison predicts the whole bowl from Section 7's $K(\lambda_z)$ and the 3D occupancy (not yet implemented).
- Jet against leading particle. For azimuthally uncorrelated proxies their minima should agree, but their bowls need not: the fitted slope depends on the $t_z$ range, which differs, and on each proxy's correlation with the $\Lambda$. Proxy independence is exact only at fixed $\lambda_z$ (Section 7).
- Panel 3 odd in $\cos\Delta\theta$. An even part is signal, or a branch term.
- The per-slice $\chi^{2}/\text{ndf}$ in `Fits/`, and the counts histogram, to see where the plane is kinematically forbidden before reading anything into its edges.

### Section 7 -- kernel moments

Section 6's bowl brackets $M_0$ without pinning it down. Section 7 goes behind it: it recovers the axis-independent azimuthal component **differentially in $\cos\theta_\Lambda$** from the 3D profile, where the kernel is exactly affine in $t_z$, and builds both moments from it.

The code calls this component `Bphi`. It is the whole axis-independent azimuthal component of $\vec P_{\rm meas}$: the detector-induced part *and* any genuine $P_N$. The two are not separated here.

#### The extraction

At fixed $(\lambda_z,\ c)$ the kernel's slope in $t_z$ is $m = K/\sqrt{1-c^{2}}$, with $K = \bar P_\varphi/\lambda_T$. Together with $\cosh\eta_\Lambda = 1/\lambda_T$ and $\sinh\eta_\Lambda = \lambda_z/\lambda_T$, this gives

$$m\sqrt{1-c^{2}} = K \quad \text{(constant in } c\text{)}, \qquad M_0 = \langle K\rangle_{w}, \qquad M_1 = \langle \lambda_z K\rangle_{w},$$

with $w(\lambda_z)$ the $\Lambda$ occupancy of each slab over the whole surface. **The 3D profile alone carries everything**: the moments through its $\lambda_z$ axis, the weights through its own per-bin entry counts, and the model test through the redundancy across $\cos\Delta\theta$ columns. Nothing else needs booking.

These moments are **sample-wide**, unlike Section 6's cell-local ones: the weights are whole-slab occupancies, so the geometric, $t_z$-odd part of the cell-local $M_1$ cancels. What remains in $M_1$ is the $\eta_\Lambda$-odd content of the sample: an A/C yield asymmetry, an A/C acceptance asymmetry, or a genuine $P_N$.

Each $\cos\Delta\theta$ column gives an independent estimate of the same $K$. They are combined with inverse-variance weights, and their scatter about the combination is kept as a $\chi^{2}$. That scatter *is* the model test: at fixed $\lambda_z$ the kernel says $m\sqrt{1-c^{2}}$ does not depend on $c$ at all. Like Section 6, the extraction is immune to a genuine ring, because $K$ comes from a $t_z$ slope and a ring of constant magnitude is flat in $t_z$.

**Symmetrising.** Replacing $w(\lambda_z)$ by $\min\big(w(\lambda_z),\ w(-\lambda_z)\big)$ gives the largest mirror-symmetric weight set that never up-weights a slab beyond what was recorded. It removes the yield asymmetry, and nothing else. The residual $M_1^{\rm sym}$ is non-zero if $K$ has a part odd in $\eta_\Lambda$, which can be an A/C *acceptance* asymmetry or a genuine $P_N$. Field reversal separates those two: a detector-induced $P_\varphi$ is odd in the field, a genuine $P_N$ is not.

#### What Section 7 does

`cKernelMoments` shows three panels:

| Panel | Content | Prediction |
|---|---|---|
| 1 | $\bar P_\varphi(\lambda_z)$, leading jet, with its own mirror image overlaid | coincide if detector-induced with an A/C-symmetric acceptance; an odd part is an A/C acceptance difference or a genuine $P_N$ |
| 2 | $\bar P_\varphi(\lambda_z)$, jet and leading particle | coincide -- at fixed $\lambda_z$ the component does not know the proxy |
| 3 | $K = \bar P_\varphi\cosh\eta_\Lambda$, with $M_0$, $M_1$, $M_1^{\rm sym}$, the yield asymmetry and $M_0^{\rm LeadP}$ | read together with panel 1 |

The same numbers are printed to stdout, since they are what the cross-config stage consumes.

**Design constraints worth preserving:**

- **The per-column fits are closed-form, not Minuit.** `WeightedLineFit()` solves the two-parameter weighted least squares exactly. There are hundreds of these per file and none is meant to be inspected, so routing each through `TF1` would buy only overhead and transient ROOT objects. Section 6's fits go through ROOT precisely because their canvases *are* meant to be looked at.
- **The $\cos\theta_\Lambda$ axis must mirror-pair.** Symmetrising pairs slab $i_z$ with slab $N+1-i_z$, which `axisLambdaZ` supports. It is a `ConfigurableAxis`, so `ComputeKernelMoments()` verifies the pairing and reports $M_1^{\rm sym}$ as unavailable rather than computing it on a mis-paired axis.
- **The validation used a known truth.** The extraction was checked on a synthetic profile carrying a prescribed azimuthal component, a deliberate yield asymmetry, and a non-trivial ring. Re-run such a check after any change to the extraction: the ring must not leak into $K$, and symmetrising must remove the yield asymmetry without moving $M_0$ appreciably.

Defaults (`maxAbsCos = 0.95`, `minEntriesCell = 30`) are parameters of `MakeKernelMomentsCanvas()`. The per-cell threshold is lower than Section 6's per-slice one because a 3D cell holds far fewer entries.

**What to check:**

- Panel 1: filled and open markers overlie. A systematic gap is an A/C acceptance difference or a genuine $P_N$; compare field polarities to tell which.
- Panel 2: jet and leading particle agree. Here, unlike Section 6, this is exact.
- $M_0$ and $M_0^{\rm LeadP}$ agree, for the same reason.
- $M_1^{\rm sym}$ small compared with $M_1$ when the $M_1$ comes from yield alone.
- The per-slab scatter $\chi^{2}$ does not grow systematically with $|\lambda_z|$.

**An independent cross-check, not yet implemented.** $\bar P_\varphi$ is also measured directly by `p2dPyStarPrimeV0_vsPzPt`, from which $\cosh\eta_\Lambda = |p|/p_T$ and $\sinh\eta_\Lambda = p_z/p_T$ follow bin by bin. That route needs no fitting at all. Two caveats: `PolMaps/PrimeV0` is filled from the ungated `POLARIZATION_PROFILE_FILL_LIST`, so it includes events without a leading jet; and it is an *axis-blind* map, into which a genuine ring leaks unless the reference axes accompanying each $\Lambda$ are antipodally balanced.

### Section 8 -- symmetry decomposition of the kernel

Two reflections act on the $(c,\ t_z,\ \lambda_z)$ cells of the 3D kernel profile:

| Operation | Action on the cell | Physical meaning |
|---|---|---|
| $M_z$ | $(c,\ t_z,\ \lambda_z)\to(c,\ -t_z,\ -\lambda_z)$ | reflection of the event through $z=0$ |
| $\mathcal A$ | $(c,\ t_z,\ \lambda_z)\to(-c,\ -t_z,\ \lambda_z)$ | reference axis replaced by its antipode, $\hat t\to-\hat t$ |
| $M_z\mathcal A$ | $(c,\ t_z,\ \lambda_z)\to(-c,\ t_z,\ -\lambda_z)$ | both |

With the identity they form a four-element group, so any cell function $F$ splits exactly into four sectors, labelled by the sign under $M_z$ and under $\mathcal A$:

$$F_{ab} \;=\; \tfrac14\big(F + a\,F\circ M_z + b\,F\circ\mathcal A + ab\,F\circ M_z\mathcal A\big), \qquad a,b=\pm1.$$

What lands in each sector follows from two facts. A detector-induced polarization is a *polar* vector and a genuine one an *axial* vector, so under any reflection that is a symmetry of the setup the first gives an odd ring and the second an even one. And $\hat n$ reverses under $\mathcal A$, so anything that does not know where the reference axis is gives a ring that is odd under $\mathcal A$ -- with no condition on the detector at all.

| Sector | $M_z$ | $\mathcal A$ | Contains |
|---|---|---|---|
| `(+,+)` | even | even | a genuine ring, averaged between $\Delta\theta$ and $\pi-\Delta\theta$ |
| `(+,-)` | even | odd | a genuine $P_N$; the near/away-odd part of a genuine ring; detector effects leaking through an A/C-asymmetric acceptance |
| `(-,-)` | odd | odd | detector-induced contributions that do not know where the reference axis is |
| `(-,+)` | odd | even | **nothing -- a null test** |

The assignments rest on two assumptions, one per reflection. $M_z$ requires a barrel whose two sides have equal acceptance, for the detector part. $\mathcal A$ requires an efficiency that does not know where the reference axis is. Each tolerates exactly what the other forbids -- $\mathcal A$ is indifferent to A/C asymmetry, $M_z$ to a jet-aware efficiency -- which is what makes the null sector informative. It was validated on a synthetic profile carrying a detector-induced component, a genuine $P_N$ and a genuine ring with different near- and away-side magnitudes: each landed in its sector, and the null stayed at the finite-bin level.

#### What Section 8 does

For each proxy, `cKernelSymmetry{Jet,LeadP}` shows the four sectors over $(\cos\Delta\theta,\ t_z)$, each averaged over $\lambda_z$ with the cells' entry counts as weights. The four sector maps are written alongside, and the $\chi^{2}$ of each sector against zero -- counted once per orbit of the group, since the four cells of an orbit carry the same information -- is printed to stdout.

**Design constraints worth preserving:**

- **The decomposition is done at fixed $\lambda_z$, and averaged only afterwards.** At fixed $\lambda_z$ the statements are exact per cell. Integrating over $\lambda_z$ first would not be: the phase-space weights of a cell and of its antipodal image differ as soon as the reference axis is correlated in azimuth with the $\Lambda$. Averaging the *sectors* afterwards is harmless, because a weighted average of sector values stays in its sector.
- **A cell is used only if all four members of its orbit clear `minEntriesCell`.** A partially populated orbit would put a missing mirror into a sector as a spurious signal.
- **All three axes are verified to mirror-pair.** The maps pair bin $b$ with $N+1-b$ on each axis; `IsMirrorPairable()` checks every edge, so a variable-width `ConfigurableAxis` is caught as well.

**What to check:**

- `(-,+)` consistent with zero. A non-zero null is a detector effect that knows where the reference axis is, or a finite-bin residual, which appears wherever the population varies across a cell differently from its images -- a near-side correlation does this, and it shrinks with the bin width.
- `(-,-)` against Sections 6 and 7: the same detector-induced component, isolated here without fitting.
- `(+,+)` as the signal estimator: free of every axis-independent detector effect, under the $\mathcal A$ assumption alone.
- `(+,-)` separated further by field reversal: a genuine $P_N$ is even in the field, a detector leak through an A/C asymmetry odd.
- The same four sectors for jet and leading particle. The `(-,-)` sector should agree between them; the genuine sectors need not.

### Section 9 -- KappaEff

Written for both ring definitions, one canvas, one panel per proxy: the **raw** $\kappa$ per mass bin, $3\langle uv\rangle/\langle w\rangle$, signal and background mixed. It is a QA of $\kappa$'s mass dependence, not a result -- $\kappa_S$ belongs to the signal extraction, like $\langle R\rangle_S$.

Both means come from the same candidates, so the first-order error keeps their covariance,

$$\mathrm{Var}(\kappa)=\frac{9}{n}\,\frac{\sigma_U^2-2\,(U/W)\,C+(U/W)^2\sigma_W^2}{W^2},\qquad C=\langle uvw\rangle-UW,$$

with $U=\langle uv\rangle$, $W=\langle w\rangle$ and the spreads $\sigma$ read from the profiles themselves. For the full ring $w\equiv1$, so $\sigma_W=C=0$ and this is the plain standard error of $3\langle u^2\rangle$. The histograms are written as `hKappaVsMass<Proxy>`.

### Section 10 -- longitudinal-ring diagnostics

Only for `useRingZ` and `useRingZT` files, into `RzDiagnostics_Canvases/`. The physics is in [The longitudinal ring](#the-longitudinal-ring-r_z-useringz); what the code does:

- **Proxy-side fold** (per proxy). The existing $\langle R_z\rangle(\Delta\varphi)$ is folded into its even (signal) and odd (leak) parts vs $\lvert\Delta\varphi\rvert$. The two halves are merged with `TProfile::Rebin`, which is exact, and summarised as: all, $\Delta\varphi>0$, $\Delta\varphi<0$, symmetrized $\tfrac12(R_++R_-)$, half-difference $D=\tfrac12(R_+-R_-)$, and the leak $A_{\Delta\varphi}D$. The identity $\langle R_z\rangle-\text{symmetrized}=A_{\Delta\varphi}D$ is exact, and $A_{\Delta\varphi}=(N_+-N_-)/(N_++N_-)$ comes from the profile's own entries, so it describes exactly the candidates that make $\langle R_z\rangle$.
- **$\chi$ sectors** (per proxy, from `RzDiagnostics/<Proxy>/pRingVsChi`). $f_{s_a s_b}(\chi)=\tfrac14\bigl[f(\chi)+s_af(-\chi)+s_bf(\pi-\chi)+s_as_bf(\chi-\pi)\bigr]$ on $\chi\in[0,\pi/2]$, fitted with $\sin^2\chi$, $\sin\chi$, $\sin2\chi$ and a constant. The shapes are those of the weights with $\theta_\Lambda$ averaged, so the amplitudes are summaries, not measurements. The axis must be uniform on $[-\pi,\pi]$ with a multiple of 4 bins, so every orbit partner is a whole bin.
- **$\varphi_{\rm AEE}$ flatness** (LeadJet and LeadP). $\langle R_z\rangle$ and $\langle R_\perp\rangle$ overlaid, with a constant fitted to $\langle R_z\rangle$; its $\chi^2$ is the test. Both profiles fill on the same candidates, but the $R_z$ one lives under `FakePolDrivers/PhiAEE/<Proxy>/`, booked only with `doFakePolDiagnosticsQA`, so the canvas is skipped quietly when that QA is off.

The symmetrized estimator removes the leak **without external input** under one assumption: at fixed $\lvert\Delta\varphi\rvert$, the fake does not know which side of the $\Lambda$ the proxy sits on. That holds exactly for mixed events. In data only a mirror-breaking effect -- the field, again -- can violate it, and the $(+,+)$ and $(+,-)$ sectors are where it would show.

**Mode check.** The ring definition is read from the exact `_`-separated tokens of the file name, `useRingZT` before `useRingZ`, and must agree with the presence of `RzDiagnostics/`; a mismatch exits `1`. A mislabelled file would otherwise be drawn, and compared downstream, as the wrong observable.

### Section 11 -- the sideband sine

Into `SidebandSine_Canvases/`. Under an axis-blind acceptance, the fake of a longitudinal ring at fixed mass and $\Delta\varphi$ is $A(m)\sin\Delta\varphi$: the shape is geometric, since $n_z\propto\sin\Delta\varphi$, and the amplitude carries the detector (`LongitudinalRing.tex`, Prop. 5.6). Each mass bin of a $(\Delta\varphi,m)$ profile is fitted with $c_0+A\sin\Delta\varphi+B\cos\Delta\varphi$:

- $A(m)$ is the sideband-sine amplitude, and $B(m)$ must vanish;
- $c_0(m)$ absorbs the even part, the $n_z^2$-weighted signal.

**Every ring definition**, from `Ring/LeadJet/MassDependence/p2dRingObservableDeltaPhiVsMass`; for the full ring this is a cheap QA of the same shape. **Longitudinal rings only**, from the two `RzDiagnostics/LeadJet/` maps split by the sign of $\eta_\Lambda$: $A(m)$ per A/C hemisphere, their half-sum (A/C-even: the polar term) and half-difference (A/C-odd: the helicity term), and $B(m)$ per hemisphere. A sign change of $A(m)$ between the sidebands that lives in the half-difference is the helicity mechanism of the note; one that lives in the half-sum is not. The fit histograms (`hSineFit{Const,Sin,Cos}_<tag>`, with `<tag>` = `AllEta`, `EtaPos` or `EtaNeg`) are written next to the canvases.

### On the duplicated `DrawVectorFieldPanel()`

It is copied almost verbatim from `plotHelicityEfficiency.cxx`, deliberately. The toy-model plotter and this post-processor are independent workflows, separately compiled and separately run, and the function is small, self-contained and stable. Sharing it through a common header would couple two otherwise unrelated build targets for very little. If it ever needs to diverge meaningfully, or grows non-trivially, that is the trigger to revisit though.

The axis-aspect correction is **not** such a divergence -- it is a bug fix, and both copies carry it. Keep it that way: a fix applied to only one copy would make the toy model and the data stop being comparable by eye on every non-square plane, silently.

### Panel registry

Canvases are described as data, not code: a `PanelSpec` table (kind, histogram names, axis titles, banner) consumed by a single `MakePanelCanvas()` that handles fetching, missing-object reporting, layout and labelling. A new coordinate system therefore costs one table, not one function. Axis-title fragments are named once and shared, so the Lab, Aee, PrimeV0 and PrimeJet versions of the same plane cannot drift apart; the ring panels are generated from the plane suffixes rather than written out four times, and the two proxies differ only by their `RingMaps/` folder.

Fetching is **all-or-nothing per canvas**. The maps are booked unconditionally and `main()` has already checked `Ring/`, so a missing histogram is a genuine anomaly -- most likely a consumer/macro name drift -- and half a canvas would hide it rather than show it. The warning names the first offender so the drift is one `grep` away.

---

## `auxiliarySummaryPlots.cxx`

**Step 6**, once per wagon, after every config has been processed. Output:
`results_consumer/auxiliarySummaryPlots.root`.

The cross-configuration aggregator. Where each per-config macro looks at one
`ConsumerResults_*.root`, this one reads *all* of a wagon's outputs plus external references and
draws them on shared canvases, so that systematic variations can be compared rather than merely
inspected one at a time.

It combines:

- the **hyperon selections** ($\Lambda$, $\bar\Lambda$, both), each its own set of consumer outputs;
- the **systematic variations** within a selection (data-like jet, randomised jet, the   minimum-$p_{\rm T}$ gate study on artificial proxies, ...);
- a **Monte Carlo reference** and a **pp baseline**, when their directories are configured;
- the **Helicity Toy Model** curve, when its path is configured.

Observables are declared in one table (`observableGroups` in the main function). Each entry is the consumer's in-file path, spelled as the consumer books it (`Ring/LeadP/EtaDependence/pRingObservableProxyEta`, `FakePolDrivers/PhiAEE/SubJet/pRingObservableVsPhiAEE`, ...), so a name can be grepped in both codes at once, and profiles from any folder flow through the same machinery. The proxy is read from the path (`ProxyOfPath`), and the axis titles from the data profile (see [Naming](#naming)). Adding an observable means adding a row, not a code path.

Beyond the overlays it produces subtracted curves against the data reference, folded versions where
symmetry makes that meaningful, $\tanh$ fits of the $\eta$ dependence, mass signal-versus-background
splits, the azimuthal- and helicity-efficiency cross-checks, the signal-extraction results read back
from `signalExtractionRing`, the error gain of the paired subtraction (`PerV0Subtraction/`), the K0S
rejection read off a config pair (`CompetingMassQA/`), the story's sine fits bin by bin in $\Delta R$
(`SineFitCorrection/DifferentialR/`), and a per-family integrated summary with a cross-family canvas
above it.

`sigExtractDir` is the sixth argument and defaults to `<consumerDir>/../results_SigExtract`, which
matches the pipeline layout, so `run_all_wagons.sh` needs no extra argument. Pass `"none"` to skip
every signal-extraction plot.

### Longitudinal families ($R_z$, $R_z^T$)

The summary reads the ring definition of every input from its **name**, so one call covers all of them. The consumer configs carry `_useRingZ` or `_useRingZT` right after the family, so a longitudinal output is simply another family whose suffix ends in the tag: `BothHyperons_useRingZ` plus `_MixedEventProxies` is exactly the file an ordinary variation lookup builds. Both definitions sit in one table, `LONGITUDINAL_RINGS` (name, file tag, display symbol), and each family whose longitudinal data file exists gets a **sibling** per definition, pointing at its table entry and written to `<Family>_RingZ/` or `<Family>_RingZT/`. Everything -- variations, the MC and pp references, the signal-extraction outputs -- resolves for it with no separate code path, and nothing changes for a wagon without such outputs. Files are built from the tags and never matched against them, so the prefix overlap of the two tags is harmless here.

The flag changes four things, and nothing else:

- **Absent variations.** Only a subset is run in $R_z$. Their absence is expected, so it is listed once per $R_z$ family, in one banner line, instead of being warned about per observable (and it is not counted again in the skip summary). A definition never run for a family, with no data file, gets one banner line too, and none of its files is read.
- **Toy Model.** Off for longitudinal families: it predicts the full ring. The references list keeps its toy entry with an empty path, so every per-reference row stays aligned.
- **Cross-family blocks** (`CrossFamily_Integrated/`) stay full-ring. The longitudinal rings are compared against the full ring in `RingVsLongitudinal/` instead.
- **Titles.** They come from many literals (`"<R>"`, `"Integrated <R>_{S}"`, `"#Delta"` plus a title) and from the consumer's own `<#it{R}>` titles. Rather than touching each, an $R_z$ family's folder is **relabelled in one pass** once it is complete: every canvas, histogram and graph under it is read back, its titles, axis titles, bin labels, legend entries and text lines are swapped to $R_z$, and it is rewritten in place. Only whole-token forms change, so a jet-radius "R = 0.4" is left alone, and no other folder is touched.

The cross-definition folders are drawn at the top level from the full-ring families, pairing each file with all its longitudinal siblings at once, and each uses only the files it finds.

#### What both folders are built from

Everything is computed from candidate moments -- $n$, $\sum y$, $\sum y^2$ -- rebuilt from each cell's mean and spread of mass-binned profiles, every bin and flow included. All of a proxy's profiles are filled on exactly its candidates, so they share one candidate set: the ring comes from each proxy's own 1D mass profile (`Ring/<Proxy>/MassDependence/pRingObservableMass`), and the $\kappa$ moments from `Ring/<Proxy>/KappaEff/`. **Nothing here is signal-extracted:** these are all candidates, signal and background mixed. The signal-extracted versions come from `signalExtractionRing`.

A ratio of two means over the same candidates keeps its covariance,

$$\mathrm{Var}(r)=\frac{\sigma_a^2-2rC+r^2\sigma_b^2}{n\,\langle b\rangle^2},\qquad r=\frac{\langle a\rangle}{\langle b\rangle},\qquad C=\langle ab\rangle-\langle a\rangle\langle b\rangle ,$$

which is used for both $\langle R_z\rangle/\langle n_z^2\rangle$ and $\kappa=3\langle uv\rangle/\langle w\rangle$.

#### `RingVsLongitudinal/` -- the headline check

Per family and proxy, one canvas, `Canvas_RingVsLongitudinal_<Proxy>`, with one column per config whose full-ring file and at least one longitudinal file exist (Data, every variation, MC and pp). A definition whose file is absent leaves a gap in its column instead of removing the column. Five series share the canvas:

| Series | Meaning |
|---|---|
| $\langle R\rangle$ (Full 3D Ring) | the full ring, fake included |
| $\langle R_z\rangle$, $\langle R_z^T\rangle$ | the longitudinal rings (open markers) |
| $\langle R_z\rangle/\langle n_z^2\rangle$, $\langle R_z^T\rangle/\langle n_z^2\rangle$ | the ring amplitude per candidate, comparable with $\langle R\rangle$ once the latter's fake is removed, under ring alignment (filled markers, emphasised) |

Each definition keeps one colour everywhere in the summary (`LONG_RING_COLOR`, `LONG_RING_MARKER`): grey for the full ring, red for $R_z$ and green for $R_z^T$. If the longitudinal rings do what they should, $\langle R_z\rangle$ and $\langle R_z^T\rangle$ are about zero for MixedEv and pp and survive only in data, while $\langle R\rangle$ carries its large fake everywhere.

Each definition also gets its ratio alone, `Canvas_RzOverNz2_<Proxy>` and `Canvas_RzTOverNz2_<Proxy>`, with the Data $-$ Var differences and the redux subset. These are categorical canvases, which have no notion of a gap, so each holds only the columns where its definition exists, and it is skipped when Data is not among them (its differences are taken against Data).

#### `RingVsLongitudinal_CheapSigExtract/`

The CheapSigExtract counterpart of the headline check, with the same columns, the same five series and the same `<Family>/<Proxy>/` layout. The rings are read from the consumer's `IntegratedCuts/<Proxy>/p2dRingCutsV0MassPeak`, so there is no fit and no sideband model. Per proxy there are three canvases (`_InMassPeak_`, `_OutOfMassPeak_`, `_InMinusOut_`): in the mass peak, in the sideband, and in $-$ out, which is how far the background pulls each definition. In-peak and sideband candidates are disjoint, so in $-$ out is plain quadrature.

The peak and sideband canvases also show $\langle R_z\rangle/\langle n_z^2\rangle$ of that region, from the `Ring/<Proxy>/KappaEff/*VsMassRegion` profiles. The ring, $n_z^2$ and their product (`pRingTimesDenVsMassRegion`) come from the same candidates, so the ratio keeps its covariance with the ratio-of-means formula above. Consumer outputs that predate `pRingTimesDenVsMassRegion` leave the ratio as a gap, never replaced by a covariance-free approximation. The in $-$ out of a ratio is not drawn.

**Which "out of peak".** Both `p2dRingCutsV0MassPeak` (Y bin 1) and the `*VsMassRegion` profiles are filled from the same two consumer flags. `v0InMassPeak` selects $|m-m_\Lambda|\le$ `PeakWindowNSigma`$\,\sigma$, and `v0InMassWindow` selects the two side bands between `SidebandInnerNSigma` and `SidebandOuterNSigma`, symmetric about the peak but no longer forced to its width. "Out of peak" is therefore always that pair of sidebands, never everything outside the peak, and both objects see the same populations. Wherever the sideband stands for the background under the peak, it is scaled by the width ratio (see [Limits of the cheap estimator](#cheapsigextract-three-cases-and-the-order-of-the-subtractions)). `FetchIntegratedByMassPeak` reads the "All $\Lambda$" bin of `p2dRingCutsV0MassPeak`, which the consumer fills next to the `Ring/` fill list, so the in $-$ out canvases and the corrections see the same candidates too.

#### `Corrections/` -- $\kappa$ and the corrected ring

The fake is subtracted and the response divided out, reducing every definition to the same quantity, the ring amplitude $P_R$ (each canvas shows the full ring, $R_z$ and $R_z^T$ side by side, wherever their files exist):

$$P^{\rm full}=\frac{R_d-R_f}{\kappa_{\rm eff}-\tfrac{\alpha^2}{3}R_dR_f}\quad\text{(exact inversion)},\qquad P^{z}=\frac{R_{z,d}-R_{z,f}}{3\langle uv\rangle}=\frac{R_{z,\rm true}}{\langle n_z^2\rangle}\quad\text{(linear, also for }R_z^T),$$

with $d$ the data sample, $f$ its mixed-event partner, and $\kappa$ and $\langle uv\rangle$ measured on the data sample. $R_z$ uses the linear form, and **not** because its own fake is small. The exact inversion is $R_{z,\rm true}=\bigl[R_{z,d}(1+\langle\delta\rangle_0)-R_{z,f}\bigr]/\kappa_z$, where $\langle\delta\rangle_0\approx\tfrac{\alpha^2}{3}R_{\rm true}R_{\rm fake}$ is the normalization of the whole sample, made of **full-ring** quantities whatever $R_z$'s own fake is. It multiplies $R_{z,d}$, so the linear form drops $\langle\delta\rangle_0R_{z,d}\sim10^{-4}R_{z,d}$: negligible even when $R_z$'s fake is as large as its signal. The full ring cannot drop the same term, because there it multiplies $R_d\approx0.8$. Plugging $R_z$ quantities into the full-ring formula would be wrong in form, since its denominator is written in terms of the full ring's fake.

Since $\kappa_{\rm eff}=3\langle uv\rangle$ for the full ring (where $u=v$) and $\kappa_z\langle n_z^2\rangle=3\langle uv\rangle$ for $R_z$ and $R_z^T$, all are **one expression**,

$$P=\frac{R_d-R_f}{3\langle uv\rangle-k\,R_dR_f},\qquad k=\begin{cases}\alpha^2/3 & \text{full ring}\\ 0 & R_z,\ R_z^T.\end{cases}$$

One routine computes it (`CorrectRing`), and only its inputs change between folders. Each input set is built by one function (`InputsOfSample`, `InputsOfSidebandSubtracted`), which the integrated and the differential folders share, so every formula exists once:

| Folder | Candidates | $\langle R\rangle$, $\langle uv\rangle$, $\langle w\rangle$ from | $\kappa$ |
|---|---|---|---|
| `Raw/` | all | the mass-binned ring profile and `KappaEff/*VsMass`, every bin and flow | exact covariance |
| `SignalExtracted/` | signal, from the fits | `IntegratedSummary/` and `KappaEff/` of `signalExtractionRing` | errors in quadrature |
| `CheapSigExtract/InPeakQA/` | peak only (**QA**) | `KappaEff/*VsMassRegion`, peak bin | the peak's own, exact |
| `CheapSigExtract/OffPeakQA/` | sideband only (**QA**) | `KappaEff/*VsMassRegion`, sideband bin | the sideband's own, exact |
| `CheapSigExtract/SidebandSubtracted/` | signal, without a fit | `KappaEff/*VsMassRegion`, peak $-$ sideband sums | from the subtracted sums, exact |

**The pairs.** Four in-wagon pairs, in this order: Data against `_MixedEventProxies` ("Data - MixedEv"), the AN-cuts pair, and the same two against the resampled mixed events, `_MixedEventProxies_10resamples` and `_MixedEventProxies_analysisCuts_10resamples` ("Data - MixedEv,10Resamp."). The tag lives in one constant, `MIXED_RESAMPLES_TAG`, and the "10" of every label is parsed from it, so the labels cannot drift from the file names. The resampled pairs subtract the same data from a fake with less jet-sampling noise (see [Event mixing and resampling](#event-mixing-and-resampling-nproxyresamples)). Each MC or pp reference joins against its own `_MixedEventProxies` run when that exists. Its signal extraction is looked for where the pipeline puts it, `<base>/../results_SigExtract`. When that is absent, the reference simply has no signal-extracted column. Several pairs share a data sample, and $\kappa$ belongs to the data sample, so each `Canvas_Kappa_<Proxy>` has one column per data sample, not per pair.

**$\alpha$ is the family's own**, from the same decay constants as the consumer ($\alpha_\Lambda=0.749$, $\alpha_{\bar\Lambda}=-0.758$). `BothHyperons` mixes the two while the exact term is per species. It uses the mean of the two $\alpha^2$, which is within 1.2% of either, on a term that is itself a $\sim10\%$ correction, so the choice moves $P$ by $\lesssim0.2\%$.

Per family and proxy each folder holds two canvases: $\kappa_{\rm eff}$ and $\kappa_z$ for every data sample, and $P^{\rm full}$ and $P^z$ for every pair. The full ring is always drawn, and $R_z$ joins it wherever its files exist.

##### CheapSigExtract: three cases, and the order of the subtractions

`CheapSigExtract/` holds three folders built from the same two-bin `*VsMassRegion` moments, plus `Canvas_KappaByRegion_<Proxy>` at `CheapSigExtract/<Family>/`:

- **`InPeakQA/`** corrects the peak region alone, background left in. It should show a nonzero signal if there is one, diluted by the background.
- **`OffPeakQA/`** corrects the sideband alone. After Data $-$ MixedEv it should be near zero for every definition, unless the combinatorial background carries a polarization correlated with the jet. A nonzero value there is informative, not a failure.
- **`SidebandSubtracted/`** is the signal estimate: every moment is sideband-subtracted first, and then corrected.

The two QA folders are **QA only, never a result**: their $P$ and their $\kappa$ are purity-weighted mixtures of signal and background. Every one of their canvas titles says so, so that a canvas read out of context is not mistaken for a result. Their value lies in the comparison: `InPeakQA/` against `SidebandSubtracted/` shows how far the background moves the corrected answer.

**Each region uses its own $\kappa$.** The inversion is a statement about one population: it divides that population's ring by that population's response. Applying the peak's $\kappa$ to the sideband would apply one population's response to another's candidates, so the QA folders never mix them.

**The order of the subtractions.** For each sample separately (data $d$ and its mixed events $f$) and for each moment $y\in\{R,\ uv,\ w\}$, the sideband is subtracted **at the level of sums**, never of means:

$$\langle y\rangle_S=\frac{\sum_Py-s\sum_By}{N_P-s\,N_B},\qquad s=\frac{w_P}{w_B},$$

with $w_P$ the width of the peak window and $w_B$ the total width of the two sidebands (below).

$\kappa_S$ and $P$ are then formed from these subtracted moments. $\kappa_S=3\langle uv\rangle_S/\langle w\rangle_S$ is therefore a dedicated $\kappa$ of the peak-minus-sideband population: neither the all-candidate $\kappa$ nor the peak's. No separate "$\kappa$ of the peak $-$ off-peak histograms" is needed, because this is exactly that object, built from the same moments.

This order is correct because the response relation is **linear in candidate sums**. Under ring alignment, every candidate set obeys $\sum R=P\sum3uv+\text{fake}$, so subtracting the sideband sums from the peak sums leaves the same relation for the signal candidates alone. Dividing through gives

$$P_S=\frac{R_{S,d}-R_{S,f}}{3\langle uv\rangle_{S,d}-k\,R_{S,d}R_{S,f}},$$

and the counts cancel. The only nonlinear piece is the full ring's $k\,R_dR_f$ term.

The other order, correcting each region first and subtracting afterwards, also works, but only with the right weights. With $U=\sum3uv$ the response sum of a region,

$$P_S=\frac{U_PP_P-U_BP_B}{U_P-U_B},$$

which reduces identically to the formula above (with $U_B$ and $N_B$ scaled by $s$). Weighting the two regions by their counts instead, $(N_PP_P-N_BP_B)/(N_P-N_B)$, is biased whenever $\langle uv\rangle_P\neq\langle uv\rangle_B$, which is the general case (see `Canvas_KappaByRegion_<Proxy>`). The relation above would be a natural closure test between the three folders, but it holds exactly only when data and mixed events have the same candidates in each region. A target that finds no mixing partner breaks it, and so do the empty resampling passes, so as a printed check it would raise false alarms. It is not implemented.

**The difference of means is not a signal estimate.** The corrections never use $\langle R\rangle_P-\langle R\rangle_B$. That difference is the `_InMinusOut_` canvas of `RingVsLongitudinal_CheapSigExtract/`, and it measures the background's lever arm. With $f=S/N_P$ the purity of the peak,

$$\langle R\rangle_P=f\,\langle R\rangle_S+(1-f)\,\langle R\rangle_B\quad\Longrightarrow\quad\langle R\rangle_P-\langle R\rangle_B=f\,\bigl(\langle R\rangle_S-\langle R\rangle_B\bigr),$$

and the signal mean is the in-peak mean pushed along that lever arm,

$$\langle y\rangle_S=\langle y\rangle_P+\frac{s\,N_B}{N_P-s\,N_B}\bigl(\langle y\rangle_P-\langle y\rangle_B\bigr)=\langle y\rangle_P+\frac{B}{S}\,(\text{in}-\text{out}).$$

When $B/S$ is small, the sideband-subtracted mean and the in-peak mean agree even if in $-$ out is large.

**The error bars are larger, as they should be.** The two regions are disjoint and each count is treated as Poisson, so with $A=\sum_P-s\sum_B$, $D=N_P-s\,N_B$ and $r=A/D$,

$$\mathrm{Var}(\langle y\rangle_S)=\frac{\mathrm{Var}(A)-2r\,\mathrm{Cov}(A,D)+r^2\,\mathrm{Var}(D)}{D^2},\quad \mathrm{Var}(A)=\textstyle\sum_Py^2+s^2\sum_By^2,\ \mathrm{Var}(D)=N_P+s^2N_B,\ \mathrm{Cov}(A,D)=\sum_Py+s^2\sum_By .$$

With no background this is the standard error of $\langle y\rangle_P$, and for $y\equiv1$ it gives exactly 1 with no error, so the full ring's $\langle w\rangle_S$ needs no special case. A Monte Carlo check (Poisson signal and background, sideband of equal population) confirmed both the mean and the error. The sideband holds $B/s$ background candidates, so, neglecting differences between the means, the error is about $\sigma_y\sqrt{S+(1+s)B}/S$, against $\sigma_y/\sqrt{S+B}$ in the peak alone. With $b=B/S$ under the peak, the ratio is

$$\frac{\sigma_{\rm sideband\text{-}subtracted}}{\sigma_{\rm in\ peak}}\simeq\sqrt{\bigl(1+(1+s)\,b\bigr)(1+b)},$$

about 1.15 at $b=0.1$ for equal widths, and 1.12 for a sideband twice as wide. That is the honest cost of removing the background, whatever estimator is used.

**The sideband-subtracted $\kappa$ keeps its covariance.** $\kappa_S=3A_{uv}/A_w$ with $A_y=\sum_Py-\sum_By$, since $N_P-N_B$ cancels in the ratio. Its first-order variance (`CheapSignalRatio`) needs only the cross sums $\sum uvw$ of each region, which `pKappaNumTimesDenVsMassRegion` holds:

$$\mathrm{Var}(\rho)=\frac{\mathrm{Var}(A_a)-2\rho\,\mathrm{Cov}(A_a,A_b)+\rho^2\,\mathrm{Var}(A_b)}{A_b^2},\quad \rho=\frac{A_a}{A_b},\quad \mathrm{Var}(A_y)=\textstyle\sum_Py^2+s^2\sum_By^2,\quad \mathrm{Cov}(A_a,A_b)=\sum_Pab+s^2\sum_Bab .$$

**Limits of the cheap estimator.** The two sidebands sit symmetrically about the peak, so for a background whose density and $\langle y\rangle_B$ are both linear in mass, $s$ times the sideband is exactly the background under the peak, whatever the two widths. What it misses is the curvature of their product, a linear density times a linear $\langle y\rangle_B$. Separate left and right sidebands would recover it, and are the natural extension.

**The sideband width.** The consumer used to force $w_B=w_P$, which made $s=1$ implicit. It no longer does, and $s$ is read from the edges of the consumer's five-bin mass-region axis (`SidebandScaleOf`), once per file and proxy, so no window is re-typed in the macro. An output without that axis (it is booked behind `doFakePolDiagnosticsQA`) falls back to $s=1$, with a warning. Widening the sideband **inwards** is what the windows are now tuned for, and it pays three times:

- **statistics:** the subtraction variance is $s^2N_B$, halved for a sideband twice as wide;
- **curvature:** for a quadratic background the count bias goes as $\langle t^2\rangle_B-\langle t^2\rangle_P$ (with $t=m-\mu$), which drops from $41\sigma^2$ for $[5.5,7.5]\,\sigma$ to $30\sigma^2$ for $[3.5,7.5]\,\sigma$, against a $\pm2\sigma$ peak;
- **composition:** the background's fake depends on mass through the decay kinematics, so a closer sideband carries a fake closer to the one under the peak.

The price is signal leaking into the sideband. The consumer's $\sigma$ is one fixed value, while the true width grows with $p_{\rm T}$, and jet $\Lambda$s are hard. At an inner edge of $3.5$ nominal $\sigma$, a high-$p_{\rm T}$ peak may be only about $2$ true $\sigma$ away, and a few percent of the signal then sits in the sideband, carrying its ring into the "no-ring" control.

> **TODO.** Check the leakage against the fitted $\sigma(p_{\rm T})$ of `signalExtractionRing` and the flatness of $\langle R\rangle$ across the sideband in `ProofOfConcept/.../VsMass/`, and move the inner edge out (e.g. $4.5\sigma$, $s=2/3$) if it is marginal.

**$\kappa$ per region.** `Canvas_KappaByRegion_<Proxy>` shows the raw $\kappa_{\rm eff}$ and $\kappa_z$ of the peak and of the sideband for every data sample, each with the ratio-of-means error. Where the two disagree, the background does not share the signal's response. That is why `SidebandSubtracted/` divides by the signal $\kappa$, and `InPeakQA/` and `OffPeakQA/` each by their own region's.

##### Errors

They are first order, with the full derivative of the exact inversion.

- The data and fake rings come from separate consumer runs and are added in quadrature. The mixed events reuse the data's $\Lambda$s, but their per-$\Lambda$ correlation, $\rho\simeq\langle\cos\zeta\rangle$ at $10^{-3}$ to $10^{-4}$ ($\rho_z$ for the longitudinal rings; `PerV0Subtraction/` measures it), makes the over-coverage negligible.
- The error of $3\langle uv\rangle$ is propagated, but its covariance with $R_d$ is not, because there is no $\langle R\,uv\rangle$ profile. This is safe: every term in it carries $\partial P/\partial D=-P/D$, so the dropped term is at most $\sim2P\sigma_D/\sigma_R\sim10^{-3}$ of the leading one.
- $\kappa$ itself is only displayed, never used in $P$. The raw $\kappa$ and all three CheapSigExtract $\kappa$ keep the covariance of $\langle uv\rangle$ and $\langle w\rangle$ (ratio of means, or `CheapSignalRatio` for the subtracted sums). Only the signal-extracted $\kappa_z$ takes their errors in quadrature, because the fits return no covariance. The two are positively correlated, both scaling as $n_z^2$, so this slightly overstates it.

##### Species combination

Each corrections folder also holds `SpeciesCombination/`, with $\tfrac12(P_\Lambda+P_{\bar\Lambda})$ and $\tfrac12(P_\Lambda-P_{\bar\Lambda})$ per proxy and pair, for every ring definition. A topological fake has the same unitless acceptance moment for both species, so it changes sign with $\alpha$, while a vorticity ring does not. The average therefore suppresses such fakes, to $0.6\%$ given $\lvert\alpha_\Lambda\rvert\neq\lvert\alpha_{\bar\Lambda}\rvert$, and the half-difference contains them with no vorticity signal (`LongitudinalRing.tex`, Prop. 6.2). Charge-driven fakes and a polarization from the magnetic field do not cancel; they land in the half-difference. The two species are disjoint samples, so their errors add in quadrature.

### Which wagon fills which column

`ProofOfConcept/` (with `StreamlinedStory/` and `EQD/`), `TemplateCorrection/` and `SineFitCorrection/` set two systems side
by side: OO, centrality-selected, and pp, minimum bias. The wagon fills the column of its own system, given by the `SYSTEM`
column of the registry, and the reference fills the other one:

| Wagon | OO column | pp column |
|---|---|---|
| OO | the wagon | `PP_REF_DIR` |
| pp | `OO_REF_DIR` | the wagon |
| PbPb | the wagon, named PbPb in labels, folders and canvases | `PP_REF_DIR` |

Everything else in the file is about the wagon itself, whatever its system, with the references drawn on top. There, its
curves are called `Data` in an OO wagon, and `pp Data` or `PbPb Data` in the others, and a pp wagon has the OO reference on
top (`OO Data`) instead of the pp one. The labels are part of many canvas names, so OO wagons keep the plain `Data`.

### `SubsampleComparison/` and `StatisticsQA/` -- did the result survive the full statistics?

The pp 2026 data were first analysed on a medium sample (LHC26ac, `PP_SUBSAMPLE_DIR`), and then in full (`PP_REF_DIR`). The
medium sample is **contained** in the full one, about 1/30 of it, so the two are not independent measurements.

`TemplateCorrection/NoSubtraction/<Species>/<Proxy>/StatisticsQA/` repeats the canvases of the folder above it that have a pp
column (OO against pp, and pp alone), with the medium sample's data and baseline there too, as green diamonds. The order is
always full data, medium data, full baseline, medium baseline. The final canvases themselves do not change. It is in the summary of every wagon whose pp column is `PP_REF_DIR`.

`SubsampleComparison/` is in the summary of the full pp wagon only, and sets the two samples side by side:

| Canvas | What |
|---|---|
| `Canvas_1_Estimates_<Proxy>` | per species, the three estimates of `EQD/` and the even part of the data's own sine $p_0$ with nothing subtracted: medium open, full filled |
| `Canvas_2_EstimatesCombined_<Proxy>` | the same, the two species combined |
| `Canvas_3_Levels_<Proxy>` | the integrated levels behind them: Data and Mix. Jet, InPeak and OutOfPeak |
| `Rz/` | the same three for $R_z$, which has no sine fits |
| `Overlays/<Species>/<Group>/` | every 1D observable of the summary's table, with the $\chi^2$ of the difference |

The strip under each plot is the difference (medium $-$ full) over its own error. For data, with $\sigma_m$ and $\sigma_f$ the
errors of the two means, the shared candidates give ${\rm Cov}=\sigma_f^2$, so

$${\rm Var}(m-f)=\sigma_m^2-\sigma_f^2,$$

where quadrature would say $\sigma_m^2+\sigma_f^2$ (`PocMeanMinusSubsetMean`, with each sample's own spread). The mixed events
stay in quadrature: the $\Lambda$s are shared, but each run borrowed its own jets, and two rings of one $\Lambda$ around unrelated
jets are nearly uncorrelated. Data $-$ Mix. Jet then has one part of each kind. The sine columns use the PDG-scaled errors of
the points above. At 1/30 all this moves the errors by about 3% at most, but it is exact for any fraction.

Two caveats. The full sample leaves out a few files (`excluded_files.txt`), so that some of the medium's candidates may be
missing from it. And the strips of one canvas are not independent of each other: the estimates share their $\Lambda$s.

### `ProofOfConcept/` -- the mass peak against three controls

The simplest question the analysis can ask: is there more ring in the $\Lambda$ mass peak than in the three places where none should be?

- the **sideband** of the same data: combinatorial background, same events, same acceptance;
- the **mixed events** of the same $\Lambda$s (`_MixedEventProxies`, single borrow): the proxy comes from another event, so the acceptance fake survives and any jet-correlated ring does not;
- **pp minimum bias**, where no medium ring is expected.

The data and mixed-event files are the centrality-selected ones (`POC_CENTRALITY_TAG`, currently `_maxCent50`), and pp is minimum bias, so its files carry no centrality tag. Every selection in `POC_SELECTIONS` (`Default/`, `AnalysisCuts/`), family, ring definition and proxy gets its own cell:

```
ProofOfConcept/<Selection>/<Family>[_<RingDefinition>]/
    <Proxy>/Canvas_Summary*_<Proxy>                           the summaries (below)
    <Proxy>/VsMass/, Integrated/, VsCentrality/, VsProxyPt/   values, differences, P
    <Proxy>/AEE/RingVsMass/                                   <R>(m) per (phi_AEE, eta_Proxy) cell, the systems overlaid
    <Proxy>/AEE/RingVsPhiAEE/, <Proxy>/EtaFits/               the fits (below), pp's own group in PpOwnBaselines/
    PurityCorrected/, SymmetrizationQA/, PpBaselineQA/        the summaries' QA, the three proxies side by side
    FreeFrequencyQA/                                          every summary and Redux/ canvas with a sine, free frequency
    Redux/
ProofOfConcept/<Selection>/Masters/SpeciesVsRing/, SpeciesCombinationQA/
ProofOfConcept/Masters/DefaultVsAnalysisCuts/
ProofOfConcept/StreamlinedStory/                              the analysis in five plots (below)
ProofOfConcept/EQD/<Species>/<Proxy>/[Rz/]                    the qualifying-exam set, R_z in Rz/ (below)
```

`Integrated/Canvas_Values` and its `Canvas_Subtracted` and `Canvas_KappaCorrected` are the **money plot**: Data InPeak against the three controls, and nothing else. The same names with `_Full` carry every sample and pairing.

**`BothHyperons` fits nothing** (note 29, T16). In one histogram of both species the two sines cancel, and the population term then stays in the fitted constant, so a fit of it is not the combination of the two species' fits. `BothHyperons` keeps every canvas that fits nothing: `VsMass/`, `Integrated/`, `VsCentrality/`, `VsProxyPt/`, the AEE mass mosaics, and the levels and InPeak differences of the summaries and of `Redux/`. A plain mean of both species is their yield-weighted mean, so it carries no failure mode of its own. It has no `AEE/RingVsPhiAEE/` or `EtaFits/`. Every fitted constant of its summaries, `Redux/` and `FreeFrequencyQA/` ($p_0$ and $\Delta p_0$ of the sine, the integrated $\tanh$ and the $\tanh$ in $\varphi_{\rm AEE}$ slices, plain and pair-symmetrised, in $R$, $P$ and $P_S$) is the inverse-variance combination of the $\Lambda$ and $\bar\Lambda$ values, the species being disjoint samples, and every pad that holds one says so. The amplitudes ($p_1$) flip with $\alpha$, so their combination would be the failure mode itself: `Canvas_SummaryP1` and `Canvas_SummaryP1OverResponse` are not drawn for it. The masters then show these combined numbers for `BothHyperons`.

#### One dilution for every estimate

Every estimate is formed on the peak's candidates: Data InPeak minus a control $X$, converted with the data's own in-peak response,

$$P=\frac{R_P-R_X}{3\langle uv\rangle_P-k\,R_PR_X},$$

the [Corrections/](#corrections----kappa-and-the-corrected-ring) formula. If the background carries no ring, this reads $f_S\,P_S$ (up to $\kappa_S/\kappa_P$), with $f_S=(N_P-s\,N_B)/N_P$ the bin-counting purity of the peak. All entries of a canvas are then diluted by the **same** $f_S$, so they compare like for like. This is why the money plot's sideband entry is InPeak $-$ OutOfPeak and not the sideband-subtracted Signal $-$ Sideband: the latter removes the background, and would sit on another scale than its neighbours.

The purity is divided out only in `PurityCorrected/`, where every entry estimates $P_S$. For the sideband the division and the subtraction agree exactly in $R$ units,

$$\frac{R_P-R_B}{f_S}=R_S-R_B,\qquad\text{since}\qquad N_PR_P=s\,N_BR_B+f_SN_PR_S ,$$

so the sideband-subtracted entry (integrated values) and the divided one (fits) differ only by the response in the conversion.

#### Errors

- **Disjoint candidates** (InPeak against OutOfPeak, OO against pp): quadrature is exact.
- **The same $\Lambda$s** (data against its mixed events): the per-candidate correlation is $\langle\hat n\cdot\hat n'\rangle=\langle\cos\zeta\rangle$, measured at $10^{-3}$ to $10^{-4}$ ($\rho_z$ for $R_z$, [What to expect](#what-to-expect)), so quadrature, as in `Corrections/`.
- **Signal $-$ Sideband**: $R_S$ is built from the sideband sums, so $\mathrm{Cov}(R_S,R_B)=-s\,\sigma_B^2/(N_P-s\,N_B)$ is propagated. Being negative, it widens the error that quadrature would understate.
- **AnalysisCuts against Default**: subsets of the same samples, so Barlow's $\sqrt{|\sigma_A^2-\sigma_D^2|}$ (masters only).

The estimates of one cell share almost all their $\Lambda$s, so their mutual agreement is tighter than their error bars suggest. Reading it as a $\chi^2$ test would overstate the consistency.

#### The fits: why an odd function plus a constant

The acceptance fakes are odd: the AEE fake in $\varphi_\Lambda-\varphi_p^*$, and its imprint on $\eta_{\rm Proxy}$ for an acceptance symmetric in $\eta$. A ring is expected to be even in both. Each profile is therefore fitted with

$$R(\eta_{\rm Proxy})=p_0+p_1\tanh(p_2\,\eta_{\rm Proxy}),\qquad R(\varphi_{\rm AEE})=p_0+p_1\sin\varphi_{\rm AEE},$$

and $p_0$ carries the even part. The sine's frequency is fixed to one, not fitted (below). On an axis symmetric about zero the odd function integrates to zero against a constant, so $p_0$ stays close to the profile's weighted mean and hardly correlates with the rest. That is why every $p_0$ and $\Delta p_0$ uses the symmetric (Hesse) error: it describes $p_0$ well, and a symmetric error is what the averages below can weight with. The fits come in three forms:

| Folder | Profile | Model |
|---|---|---|
| `EtaFits/Integrated/` | $R(\eta_{\rm Proxy})$ over every $\varphi_{\rm AEE}$ | $\tanh$ |
| `AEE/RingVsPhiAEE/` | $R(\varphi_{\rm AEE})$ in $\eta_{\rm Proxy}$ slices | $\sin$, frequency fixed (free in `FreeFrequencyQA/`) |
| `EtaFits/VsPhiAEE/` | $R(\eta_{\rm Proxy})$ in 8 $\varphi_{\rm AEE}$ slices | $\tanh$ |

**The sine's frequency is fixed.** The sine of $R(\varphi_{\rm AEE})$ is kinematic ([What the sine $p_0$ measures](#what-the-sine-p_0-measures)): its frequency is one exactly, whatever the detector, and a perfect detector makes a pure first harmonic, $p_1\sin\varphi_{\rm AEE}+q_1\cos\varphi_{\rm AEE}$ (note 27, `27 - MassDependencies_AnalyticSine_CorrectionProcedures.tex`). A fitted $p_2$ is therefore no result to interpret, and fixing it makes the fit linear in $p_0$ and $p_1$. Its $\chi^2$ is then exactly quadratic, with a single minimum, which the normal equations give in closed form:

$$A\,\theta=c,\qquad A_{jk}=\sum_iw_i\,b_j(x_i)\,b_k(x_i),\qquad c_j=\sum_iw_i\,b_j(x_i)\,y_i,\qquad{\rm cov}(\theta)=A^{-1},$$

with $\theta=(p_0,p_1)$, the basis $b=(1,\sin x)$, and $w_i=1/e_i^2$ over the bins `TProfile::Fit` uses (entries and a non-zero error), at their centres (`FitFixedScale`, through `SolveLinear`). One Cholesky decomposition of $A$ gives both the solution and the covariance, as in ROOT's `TLinearFitter`: the fit `TProfile::Fit` runs on a linear formula such as `"1 ++ sin(x)"`, where `++` separates the terms of a model linear in its parameters. It is written out by hand so the algebra can be read. MIGRAD and HESSE converge to the same point and errors, and MINOS returns the same symmetric errors, since a quadratic $\chi^2$ is exactly parabolic. On 40 random profiles, Minuit2 and `TLinearFitter` both agree with the closed form to $10^{-9}$, in the parameters and in the errors. There is no seed and no convergence to fail, and the errors of $p_1$ are symmetric. Evaluating the sine at the bin centres puts the finite-bin factor $\sin(w/2)/(w/2)$, $0.9984$ for 32 bins, into $p_1$, as before; $p_0$ is unaffected.

**The free-scale fits.** The $\tanh$, and the free-frequency sine of `FreeFrequencyQA/` (below), are exactly invariant under $(p_1,p_2)\to(-p_1,-p_2)$: they are fitted free and then canonicalised onto $p_2>0$, which puts the sign in $p_1$. The free sine is worse, since on $N$ bins over a full period $\sin(p_2x)$ at $p_2=N\pm1$ coincides with $\mp\sin x$ at every bin centre, and a free frequency lands on those aliases. Its $p_2$ is bounded to $[0,2]$, far from them, which also leaves the sign to $p_1$. For small $p_2x$ both degenerate to $p_1p_2x$, so only the product is constrained and the $(p_1,p_2)$ contour is a long curved valley. MINOS maps it, and its asymmetry is itself the sign that the two have not separated. $p_2$ is drawn only where $|p_1|\geq2\sigma$.

**`FreeFrequencyQA/`** keeps the sine fit as it was before its frequency was fixed, $p_0+p_1\sin(p_2\varphi_{\rm AEE})$ with $p_2$ free, next to every canvas that used it. In `AEE/RingVsPhiAEE/` (and `PpOwnBaselines/`) it holds that fit's own canvases, drawn as the main ones are and with `Canvas_p2VsEta`, and the two fits set against each other slice by slice:

- `Canvas_DeltaChi2VsEta`: $\chi^2(p_2=1)-\chi^2(p_2\ {\rm free})$. The fixed model is the free one at $p_2=1$, so this is the likelihood-ratio test of $p_2=1$: a $\chi^2$ with one degree of freedom where $p_2=1$ holds, mean one per slice, with each series' sum in its label. It is negative only where the free fit stopped short of its minimum.
- `Canvas_p0ShiftVsEta` and `Canvas_p1ShiftVsEta`: how far freeing $p_2$ moves each parameter, in units of the fixed fit's error. They carry no error bars: both fits share every candidate, so their difference is known far better than either error.

`<Selection>/<Family>/FreeFrequencyQA/` repeats every summary and `Redux/` canvas that holds a sine, in the same layout, with the free sine in place of the fixed one (`PpBaselineQA/` holds none and is not repeated). Its `PerSlice/` follows `gPocPerBinNominalOnly`, as the AEE mosaics do. The masters, `EQD/` and the presentation canvases take the fixed sine alone.

**Every fit is on one mass region of one file**, from the consumer's `...VsMassRegion` bookings, so a $\Delta p_0$ has the same dilution as the InPeak differences. The fitted samples come in two groups, the reference first (every $\Delta p_0$ is reference minus sample):

| Group | Samples | Written to |
|---|---|---|
| OO | Data InPeak, Data OutOfPeak, MixEv InPeak, pp InPeak | the folders above |
| pp | pp InPeak, pp OutOfPeak, pp MixEv InPeak | `PpOwnBaselines/` (not the fits in $\varphi_{\rm AEE}$ slices) |

**The $\eta_{\rm Proxy}$ slices are single bins of the fine axis**, never merged ones, so no slice straddles the acceptance edge. The edge is found from the occupancy of the data's all-candidates map: the outermost filled bin of each side holds the edge and is dropped, and the narrower side sets both. Every bin from there to the centre is a slice of its own, mirrored, so the fits and their condensed values use the whole acceptance ($|\eta|<0.5$ for the jets, `maxLeadJetEta`; $|\eta|<0.9$ for the leading particle). The two bins around zero are fitted separately too, each on its own side: $R(\varphi_{\rm AEE})$ turns over with the sign of $\eta_{\rm Proxy}$, so a fit across zero would mix two opposite sines, and its $p_0$ would no longer be the even part. Their merge, a centre slice $[-w,w]$, is kept for display only, as what "zero" looks like (`Overlay/`, and `PerSlice/` with no curve and "not fitted"). Only `POC_ETA_SLICES_PER_SIDE` (five) of the slices per side, evenly spaced, and the centre slice are drawn on their own (`Overlay/`, `PerSlice/`), which keeps those canvases readable; the parameter canvases show every slice. The all-candidates map only decides the edges. The fitted values always come from each sample's own region map. One set of slices must serve every sample, because $\Delta p_0$ is formed slice by slice and the symmetrization pairs a slice with its mirror, and the all-candidates occupancy is the most robust estimate of the edge.

**Condensing.** Each $p_0$, $\Delta p_0$ and $p_1$ series is reduced to one number, the inverse-variance weighted mean, in closed form. When the slices scatter more than their errors allow, the error is scaled by $\sqrt{\chi^2/{\rm ndf}}$ (the PDG prescription), and every canvas showing such a value says "PDG-error". On the parameter canvases each constant is drawn with its $\pm1\sigma$ band hatched in its series' colour and, where the scaling widens it, the PDG band behind it in solid, the palest shade of the same colour (`PaleTint`); the numbers sit on one power of ten. `SymmetrizationQA/` repeats it on the pair averages $\tfrac12[y(+x)+y(-x)]$, which cancel any part odd in the sliced axis exactly, whatever the statistics of the two sides. The pair half-differences show that odd part.

For the sine fits the odd part of $p_1$ **is** the amplitude: $R(\varphi_{\rm AEE})$ turns over with the sign of $\eta_{\rm Proxy}$, so a plain average of $p_1$ cancels, and $\tfrac12[p_1(+\eta)-p_1(-\eta)]$ is the amplitude as seen at positive $\eta$, the same convention as the $\tanh$ amplitude.

> **TODO.** The $\Delta p_0$ are converted with the integrated in-peak $3\langle uv\rangle$, while a fit weights its candidates per bin, by inverse variance. A proper $P_R$ needs the sine's own response, $r_0$, applied slice by slice and per mass region. The profile's spread measures it ([`Note27Checks/`](#note27checks----the-checks-of-note-27)).

#### What the summaries show

At the root of each `<Selection>/<Family>/<Proxy>/` folder. Their QA folders (`SymmetrizationQA/`, `PurityCorrected/`, `PpBaselineQA/`) stay one level up, in `<Selection>/<Family>/`, with the three proxies side by side, which keeps the tree shallow:

- **`Canvas_SummaryR` and `Canvas_SummaryP`**: the four levels (Data InPeak, Data OutOfPeak, MixEv InPeak, pp InPeak), then, per baseline (sideband, MixEv, pp), the InPeak difference and one column holding its three $\Delta p_0$ side by side, told apart by marker.
- **`Canvas_SummaryP1` and `Canvas_SummaryP1OverResponse`**: the odd amplitudes of every fitted sample, raw and over each sample's own $3\langle uv\rangle$. The second is a heuristic for whether the larger $p_1$ of the mixed events is a response effect, since mixing changes the $\Lambda$-proxy geometry, but a fake need not scale with the response.
- **`PpBaselineQA/`**: why pp cannot replace the mixed events as the fake baseline. The departure of the cheap pp estimate from the mixed-event one splits exactly,

$$(R_P-R_{\rm pp})-(R_P-R_{\rm mix})=(R_{\rm mix}-R_{\rm mix,pp})-(R_{\rm pp}-R_{\rm mix,pp}),$$

into the fake mismatch between the two systems and pp's own residual over its mixed events.

**`Redux/`** is the reduced set for presentation: OO on the left and pp on the right, **on one shared $y$ range**, each with its InPeak, OutOfPeak and own MixEv InPeak. It has the integrated values and their estimates, and the fitted $p_0$ and $\Delta p_0$ from two fits only, the sine in $\eta$ slices and the integrated $\tanh$, with `PurityCorrected/` and `SymmetrizationQA/` as above.

**The masters** set the cells against each other, in $P$ only, since $R$ units are not comparable across ring definitions. Each sits in a `Masters/` folder at the lowest level that holds every cell it compares: next to the family folders for the per-selection ones (they span families, so no single family folder can hold them), and at the top of `ProofOfConcept/` for the selections compared. `<Selection>/Masters/SpeciesVsRing/` puts the species on the axis and the ring definitions as series: a true aligned ring agrees across species (independent samples) and across definitions (same $\Lambda$s, very different fakes). `<Selection>/Masters/SpeciesCombinationQA/` shows $\tfrac12(P_\Lambda\pm P_{\bar\Lambda})$, as in `Corrections/`. `Masters/DefaultVsAnalysisCuts/` sets the selections side by side, with their Barlow differences.

#### `StreamlinedStory/` -- the analysis in five plots

The proof of concept above shows everything. This folder tells the story in five plots, for every selection of `STORY_SELECTIONS` (`Default/` and `AnalysisCuts/`, as above, then `RandomJet/`, [below](#randomjet----the-same-story-against-random-directions)), species and proxy:

```
ProofOfConcept/StreamlinedStory/<Selection>/<Species>/<Proxy>/
    Canvas_1_IntegratedR[_InMinusOut][_10Resamples]    the full ring: integrated <R> of the four samples
    Canvas_2_IntegratedRz[_InMinusOut][_10Resamples]   the same for R_z
    Canvas_3_SineP0R[_InMinusOut][_PDG][_10Resamples]  the even part of the full ring's sine p0
    Canvas_4_SineDeltaP0R[_PDG][_10Resamples]          its in-peak Data - Mix. Jet, subtracted bin by bin
    Canvas_4_1_SineDeltaP0R[_PDG][_10Resamples]        the same, each system followed by its data InPeak - OutOfPeak
    Canvas_5_SineInterceptR[_PDG][_10Resamples]        each sample's line p0 = C_0 + C_1 p1: its intercept and slope
    NonSymmetrizedQA/                                  plots 3, 4 and 4_1 from every eta_Proxy bin, no pairing
    SineFitQA/<System>/                                the fits behind plot 3, without the resampled mixed events
    SineFitQA/<System>/SymmetrizationQA/               their odd parts
    SineFitQA/<System>/NonSymmetrizedQA/               p0 and Delta p0 per bin, with the every-bin constants
    SineFitQA/<System>/P0VsP1/                         p0 against p1, one canvas per sample (the leak test)
    SineFitQA/<System>/With10Resamples/                the same fits with them, for QA (no PerSlice/)
    SineFitQA/<System>/With10Resamples/P0VsP1/         p0 against p1 of the resampled mixed events
    SineFitQA_Clean/<System>/                          the main fits again for presentation, p0 called R_0 (below)
    SineFitQA_Clean/<System>/NonSymmetrizedQA/         its Delta R_0 from every bin
    SineFitQA/<System>/FreeFrequencyQA/                the main view's fits with the frequency free, and the two compared
    SineFitQA/<System>/Note27Checks/                   the checks of note 27 (below)
    FreeFrequencyQA/                                   plots 3 to 5 from the free-frequency sine, single borrow
    FreeFrequencyQA/NonSymmetrizedQA/                  its plots 3, 4 and 4_1 from every bin
```

Each plot sets the full ring against $R_z$, or fits it, so the folder is keyed by species rather than by family and ring definition, and the names are numbered so they list in story order. Every canvas has four columns split by dashed lines -- OO Data, Mix. Jet OO, pp Data, Mix. Jet pp (Rand. Jet in `RandomJet/`) -- each holding its InPeak and OutOfPeak value side by side (filled and open markers). There are no value/sigma strips, and the pad titles are centred.

The key names the two windows by their mass, "$m_{V0}\in m_\Lambda\pm2\sigma$" and "$m_{V0}\in m_\Lambda\pm[3.5\sigma,7.5\sigma]$". The edges are read from the OO data's own file (`LoadMassRegionEdges`, with a warning if pp ran with other windows). The output does not keep the unit they were set in, so $\sigma$ comes from `run_all_wagons.sh`, whose `SIGMA` is passed as the macro's seventh argument (`massWindowSigma`); it must match the consumer's `LambdaMassSigma`. Without it, or without the edges, the key falls back to InPeak and OutOfPeak. These are the consumer's own windows (`PeakWindowNSigma`, `SidebandInnerNSigma`, `SidebandOuterNSigma`), from which it builds both its region flags and the five-bin axis the edges are read from. They are not the windows `run_all_wagons.sh` passes to `signalExtractionRing` (`SIGEXTRACT_OPTS`), which serve `SignalExtraction/` and `AEE_SignalExtracted/` and may differ.

> **These windows are approximate, by design.** $\sigma$ is **one fixed number** taken from earlier fits of the integrated peak. It is not the mass resolution of the $\Lambda$s in any given window: the resolution depends on the daughters' momenta (and on $\varphi_{\rm AEE}$), and a hard $\Lambda$'s peak can be much wider than $\sigma$. "$\pm2\sigma$" therefore does **not** mean a fixed fraction of the signal, and the sideband is not guaranteed to be free of signal tails at every $p_{\rm T}$. The windows exist only to give the cheap, fit-free signal extraction of this folder and of `CheapSigExtract/` an approximate peak and an approximate background. Nothing sensitive to the line shape should be built on them. This block and a comment in the macro are the only places that say so: neither the log nor the canvases repeat it, since it holds for every run by design. The log speaks only when no $\sigma$ was passed, and then the keys fall back to InPeak and OutOfPeak.

- **Plots 1 and 2** are the means of each mass region, from the same `KappaEff/*VsMassRegion` moments as `Corrections/`. `_InMinusOut` is their difference per column, in plain quadrature (disjoint candidates). Plot 1's four columns, for the even part of $p_0$, are `TemplateCorrection/NoSubtraction/`'s `Canvas_1` (Mix. Jet) and `Canvas_5` (the template) ([below](#templatecorrection----note-29s-template-correction)).
- **Plot 3** fits $p_0+p_1\sin\varphi_{\rm AEE}$ in every $\eta_{\rm Proxy}$ bin of the acceptance (`PocEtaSlices`, as in `AEE/RingVsPhiAEE/`) and reports the **even part** of $p_0$: each bin is averaged with its mirror, $\tfrac12[p_0(+\eta)+p_0(-\eta)]$, with equal weights (`PocSymmetrize`), and the pair averages are condensed over $|\eta_{\rm Proxy}|$ into their inverse-variance mean (`PocFitConstant`). This removes the odd part, the opening-angle leak above all, exactly ([The pair symmetrization, precisely](#the-pair-symmetrization-precisely)), and it is the constant of `TemplateCorrection/` too (`Gradation/`, `Redux/`, `NoSubtraction/`, [its section](#templatecorrection----note-29s-template-correction)). A bin without a mirror drops out. The plain canvas carries that mean's error. `_PDG` scales it by $\sqrt{\chi^2/{\rm ndf}}$ where that exceeds one ($J-1$ degrees of freedom over $J$ pairs), and shows each constant's $\chi^2/{\rm ndf}$ beside it. `_InMinusOut` is the difference of each column's two constants, in quadrature (disjoint candidates), with plain or PDG-scaled errors as for the constants themselves. The sine is not fitted for $R_z$: $\langle R_z\rangle$ is kinematically flat in $\varphi_{\rm AEE}$ (see [What is expected to vanish](#what-is-expected-to-vanish-and-what-is-not)), so there is no sine to fit.
- **The `_10Resamples` twins** swap the mixed columns for the resampled mixed events (`MIXED_RESAMPLES_TAG`, last in the file name): centrality-selected in OO, minimum bias in pp. A twin without resampled files is skipped and counted. The macro reads resampled files for the mixed events alone, so `RandomJet/` has no twins.
- **Plot 4** is the in-peak Data $-$ Mix. Jet difference of the same $p_0$, one column per system. The difference is formed **in each $\eta_{\rm Proxy}$ bin** and only then paired and condensed, as for plot 3. The $\eta$ dependence that $p_0$ keeps is much the same in the data and in its mixed events, so it cancels bin by bin, and the constant fitted to the differences has a smaller $\chi^2/{\rm ndf}$ (and a smaller PDG scaling) than the levels of plot 3. The two fits' errors are combined in quadrature, as for every $\Delta p_0$. `_PDG` is as for plot 3.
- **Plot 4_1** follows each of plot 4's columns with its system's data InPeak $-$ OutOfPeak, also formed bin by bin and then paired and condensed (disjoint candidates, so quadrature is exact). Plot 3's `_InMinusOut` subtracts the two condensed levels instead. The two weigh the bins differently, and coincide when the two regions' errors are proportional bin by bin. Only the bin-by-bin difference has a $\chi^2/{\rm ndf}$, which says whether the two regions share their $\eta$ dependence (the leak, above all).
- **Plot 5** fits, for each sample, the line $p_0=C_0+C_1\,p_1$ through its bins (the points of `P0VsP1/`), with the errors of both coordinates ([below](#the-line-through-the-points)). $C_0$, the $p_0$ where the sine vanishes, stands beside $C_1$, the slope of the leak, on the layout of plot 3. `_PDG` scales both errors by the line's $\sqrt{\chi^2/{\rm ndf}}$ where that exceeds one, and shows the $\chi^2/{\rm ndf}$ in a third panel. The line goes through every bin and frees $C_0$ of the leak by construction, so it has no even part: it is drawn once, in the folder itself.
- **`NonSymmetrizedQA/`** redraws plots 3, 4 and 4_1, every twin, with each constant condensed over **every** $\eta_{\rm Proxy}$ bin instead, both signs, without pairing. With equal errors on the two sides of each pair, this constant equals the even part, with the same unscaled error. It differs in two ways. Its $\chi^2$ counts the odd part as scatter, $\chi^2_{\rm every}=\chi^2_{\rm even}+\sum_j(o_j/\sigma_{o,j})^2$ with $o_j$ the half-difference of pair $j$, over $2J-1$ degrees of freedom instead of $J-1$, so the leak inflates its PDG scaling. And where the two sides' errors differ (an A/C difference in statistics), part of the odd part enters its value.
- **The fits behind plots 3 to 5** are made once per system (OO and pp) and drawn twice: `SineFitQA/<System>/` leaves the resampled mixed events out, since they crowd every parameter canvas, and `With10Resamples/` below it has everything, for QA. Each view shows the story's constant first: `PerSlice/`, $p_1$ and $\chi^2/{\rm ndf}$ per bin, and the pair averages of $p_0$ and $\Delta p_0$ over $|\eta_{\rm Proxy}|$ with their constants (`Canvas_*_Symmetrized`, plot 3's and plot 4's values). `SymmetrizationQA/` holds their odd parts (`Canvas_*_OddPart`, $p_1$'s included), and `NonSymmetrizedQA/` the $p_0$ and $\Delta p_0$ of every bin with the every-bin constants. The per-family folders of `ProofOfConcept/` keep their own layout, with the pair averages in `SymmetrizationQA/`. Its `PerSlice/` holds the shown slices only and follows `gPocPerBinNominalOnly`, as the AEE mosaics do. `RandomJet/` counts as nominal there, since it holds the Default selection's events.
- **`P0VsP1/`** plots, for each sample of its view, the sine $p_0$ of every $\eta_{\rm Proxy}$ bin against its $p_1$ (both with their symmetric errors from the sine fit; converged fits only). The points take the `Overlay/` canvases' colours: blue below $\eta=0$ and red above, deeper further out, open below and filled above (no fitted bin straddles zero), with a colour bar in the right margin mapping them back to $\eta_{\rm Proxy}$. It is the direct test of the opening-angle leak ([below](#the-opening-angle-leak-into-p_0)): a leak puts the points on a line through the origin, an offset common to all bins shifts that line, and a ring also bends it ([below](#the-line-through-the-points)). The line of plot 5 is drawn over the points with its $\pm1\sigma$ band, and its coefficients and $\chi^2/{\rm ndf}$ in a box.
- **`SineFitQA_Clean/<System>/`** redraws the main view's fits for presentation, one mass region per canvas and $p_0$ called $R_0$. `PerSlice/` (the shown slices, following `gPocPerBinNominalOnly`) has Data and its control of one region with their sine curves, labelled by sample alone, and the model in a box; `Canvas_R0VsEta_{InPeak,OutOfPeak}` the $R_0$ of every bin, nothing fitted; `Canvas_EvenPartVsAbsEta` the even part $\tfrac12[y(+\eta)+y(-\eta)]$ over $|\eta_{\rm Proxy}|$ of the data's in-peak $R_0$ and of each in-peak $\Delta R_0$, a constant fitted to each (the pair averages of `SineFitQA/<System>/`); `Canvas_DeltaR0` the system's two $\Delta R_0$, InPeak $-$ OutOfPeak (plot 4_1) and Data $-$ control (plot 4), even parts, PDG-scaled. Its `NonSymmetrizedQA/` holds `Canvas_DeltaR0VsEta`, plot 4's in-peak differences bin by bin with the constant fitted to every bin, and `Canvas_DeltaR0` from the every-bin constants. A system's own canvases name its own mass windows. `Canvas_DeltaR0` condenses exactly the pair averages of `Canvas_EvenPartVsAbsEta`, which shows what each subtraction removes from the even part, slice pair by slice pair.
- **`FreeFrequencyQA/`** repeats plots 3 to 5 with the free-frequency sine, single borrow only (the resampled mixed events are not refitted), with its own `NonSymmetrizedQA/`, and `SineFitQA/<System>/FreeFrequencyQA/` holds that sine's fits, in the layout above, its `P0VsP1/` and the comparison canvases of [The fits](#the-fits-why-an-odd-function-plus-a-constant).
- **`SineFitQA/<System>/Note27Checks/`** holds the checks of note 27 on the main view's samples ([below](#note27checks----the-checks-of-note-27)).
- The files are built by `PocMakeCell`, as for the rest of `ProofOfConcept/`.
- **`SineFitCorrection/DifferentialR/`** repeats plots 3 and 4 bin by bin in $\Delta R$ ([its section](#sinefitcorrectiondifferentialr----the-storys-sine-fits-bin-by-bin-in-delta-r)).

"OO", "pp", "Mix. Jet" and "Rand. Jet" are story constants (`STORY_SYSTEM`, `STORY_MIXED_LABEL`, `STORY_RANDOM_LABEL`); the rest of the macro still says "MixedEv Jet" and "Rand Jet".

##### What can be compared, and what needs $\kappa$

Everything here is in $R$ units, and each canvas is a null test **within its own ring definition**: is the data's mass peak different from the three places where no ring should be? A response factor rescales the signal of every column alike, so it changes neither the sign nor the significance of such a difference, and none is needed to read a canvas.

One is needed to compare magnitudes **across** canvases. Each estimator responds to a true ring $\vec P=P_R\,\hat n$ with its own factor (see [Corrections/](#corrections----kappa-and-the-corrected-ring)):

| Estimator | Response to $P_R$ | Ideal detector |
|---|---|---|
| $\langle R\rangle$ | $3\langle u^2\rangle-k\,R_dR_f$ | $1$ |
| $\langle R_z\rangle$ | $3\langle uv\rangle=\kappa_z\langle n_z^2\rangle$ | $\langle n_z^2\rangle$, about $0.45$ near-side |
| sine $p_0$ of $R$ | $c$ (below) | $c<1$ |

The same ring therefore gives an $\langle R_z\rangle$ about half as large as $\langle R\rangle$, while their fakes are unrelated (the full ring's is huge, $R_z$'s nearly zero), so a level does not compare across definitions in either direction. $R_z/\langle n_z^2\rangle$ is the $\kappa_z=1$ approximation of the proper conversion $R_z/3\langle uv\rangle$. Both moments are in `KappaEff/`, so where a conversion is made it should be the full one. It belongs on differences (Data $-$ Mix. Jet), where the inversion is defined: dividing a level by its own sample's response rescales its fake as well, and the mixed events' $\langle n_z^2\rangle$ is not the data's, since their jets are borrowed.

##### What the sine $p_0$ measures

For an isotropic decay, fixing the decay azimuth $\varphi^*$ pulls $\hat p^*$ towards $\hat e(\varphi^*)=(\cos\varphi^*,\sin\varphi^*,0)$: with $\cos\theta^*$ uniform, $E[\hat p^*\,|\,\varphi^*]=\tfrac{\pi}{4}\,\hat e(\varphi^*)$, so

$$E[R\,|\,\varphi^*]=\frac{3\pi}{4\alpha}\,\hat n_T\cdot\hat e(\varphi^*),$$

with $\hat n_T$ the transverse part of $\hat n$. For a $\Lambda$ at mid-rapidity, $\hat n_T\perp\vec p_\Lambda$ with the sign of $\eta_{\rm Jet}$, and $\varphi^*=\varphi_\Lambda-\varphi_{\rm AEE}$, so $E[R\,|\,\varphi_{\rm AEE}]\propto\mp\sin\varphi_{\rm AEE}$. The sine of $R(\varphi_{\rm AEE})$ is kinematic: odd in $\eta_{\rm Jet}$, flipping with $\alpha$ (the identity behind the $\Lambda/\bar\Lambda$ flip), and of order one in amplitude. Nothing in it is instrumental. The fake comes from the efficiency: cowboy and sailor pairs (the sign of $\sin\varphi_{\rm AEE}$ for $B>0$) are not reconstructed alike, so the $\varphi_{\rm AEE}$ population is not uniform, and the mean of $R$ picks up that order-one modulation, weighted by it.

The sine $p_0$ is therefore, as far as the model holds, the unweighted mean of the bin means of $R(\varphi_{\rm AEE})$: the odd sine decouples from the constant over a symmetric axis. It is the mean the sample would have with a uniform $\varphi_{\rm AEE}$ population, and it is blind to any efficiency that depends on $\varphi_{\rm AEE}$ alone within a slice, up to the efficiency's variation inside a bin. The price is part of the signal. A transverse $\vec P$ makes the $\varphi^*$ distribution anisotropic too, and flattening it removes the part of the ring that rides on the kinematic modulation. To first order in $P_R$ this is the $k\,R_dR_f$ term of the inversion, bin by bin, so the response is

$$c=\overline{\,3\langle u^2\rangle_b-k\,\bar R_b^{\,2}\,},$$

with $\bar R_b$ the bin means of $R(\varphi_{\rm AEE})$ (of the data or of the mixed events: the ring is a small correction to them), averaged over the bins and then over the slices. For the full ring and an ideal detector, $3\langle u^2\rangle_b$ averages to one over $\varphi_{\rm AEE}$ (without conditioning, $\langle(\hat p^*\cdot\hat n)^2\rangle=1/3$) and $\bar R_b=p_1\sin\varphi_{\rm AEE}$, so in each slice

$$c=1-\frac{\alpha^2}{6}\,p_1^2,$$

even in $\eta_{\rm Jet}$: one at the centre, smallest at the edges. A true ring is therefore **not flat** in $\varphi_{\rm AEE}$. Besides its constant, it carries a $\cos2\varphi_{\rm AEE}$ term, which the sine fit leaves out without bias, since it is orthogonal to both the constant and the sine over the full period. Toys (isotropic decays, independent jets, 32 bins in $\varphi_{\rm AEE}$) confirm it:

- With jets in $|\eta|<0.6$ and $P_R=0.2$: $c\simeq0.88$ over 10 or 30 slices, and 0.91 over 2, whose coarser bins dilute $p_1$. Both match the bin-level formula to $0.002$.
- With jets in $|\eta|<0.5$ and $P_R=0.1$: $c$ runs from 0.81 in the outer slices to 1.00 in the central ones, matching $1-\alpha^2p_1^2/6$ to three decimals. The $\cos2\varphi_{\rm AEE}$ term is $-7\%$ to $-14\%$ of $P_R$.

Both are far from $\langle n_z^2\rangle+(1-3\pi^2/32)\langle n_T^2\rangle\simeq0.60$, the value if every candidate were conditioned on separately. Neither term needs more than the profile itself. Since $3\langle u^2\rangle_b=k\langle R^2\rangle_b$, the response is $k$ times the equal-weight mean of the variance of $R$ within the bins,

$$c=r_0=\frac{\alpha^2}{3}\,\overline{{\rm Var}_b(R)},$$

note 27's $r_0$. A `TProfile` keeps what it needs (the sum of $w\,y^2$ per bin), and `Note27Checks/Response/` draws it. For a perfect detector it is $1-\tfrac{\alpha^2}{6}(p_1^2+q_1^2)$: the form above, with the cosine below.

**The fitted constant against the Fourier constant.** The fit weighs the bins by their errors, that is by the population, $1+A_{\rm pop}\sin\varphi_{\rm AEE}+B\cos\varphi_{\rm AEE}$ with $A_{\rm pop}=2\langle\sin\varphi_{\rm AEE}\rangle$ and $B=2\langle\cos\varphi_{\rm AEE}\rangle$ over the slice's candidates. The unweighted mean of the bin means, the Fourier constant $c_0$, weighs them alike. For a profile $c_0+s_1\sin\varphi_{\rm AEE}+q_1\cos\varphi_{\rm AEE}+c_2\cos2\varphi_{\rm AEE}$, the normal equations give, at first order in $B$ (note 27),

$$p_0=c_0+\frac{A_{\rm pop}^2}{4-2A_{\rm pop}^2}\,c_2+\frac{B}{2-A_{\rm pop}^2}\,q_1 .$$

The fit removes the population products of the harmonics it fits, and keeps those of the harmonics it does not. The last term is a welcome one. The helicity efficiency (HEE) enters $c_0$ as $-\tfrac12Bq_1$: $B$ is largely the HEE seen in $\varphi_{\rm AEE}$, and $q_1=\tfrac{3\pi}{4\alpha}\langle\sin\chi\tanh\eta_\Lambda\rangle$ is its partner in the profile. The sine-only fit keeps $+\tfrac12Bq_1$, so its $p_0$ is blind to the HEE at first order. A fit with a free $\cos\varphi_{\rm AEE}$ term returns $c_0$ and lets the HEE back in, so it serves as a diagnostic (`Note27Checks/CosineTerm/`), never as the estimator. Both vanish with the proxy sides balanced, where $q_1=0$.

##### The opening-angle leak into $p_0$

$p_0$ is blind to an efficiency that depends on $\varphi_{\rm AEE}$ alone, but not to one that also depends on the decay orientation, since that reweights $\hat p^*$ inside a bin. The cowboy/sailor geometry is such a case. Its sign is that of $(\vec p_T^{\,p}\times\vec p_T^{\,\pi})_z\propto P_T\,p^*\sin\theta^*_z\sin\varphi_{\rm AEE}$, so a cut on the daughters' transverse opening (the DCA cuts, above all) acts on $s=\sin\theta^*_z\sin\varphi_{\rm AEE}$, not on $\varphi_{\rm AEE}$ alone. To first order, $\varepsilon\propto1+a\,s$. With $\cos\theta^*_z$ uniform, $\langle\sin\theta^*_z\rangle=\pi/4$ and $\langle\sin^2\theta^*_z\rangle=2/3$, so the conditional mean of $\hat p^*_T$ grows by a factor $1+\tfrac{4a}{\pi}\left(\tfrac23-\tfrac{\pi^2}{16}\right)\sin\varphi_{\rm AEE}$ and

$$R(\varphi_{\rm AEE})\simeq p_1\sin\varphi_{\rm AEE}+\frac{4a}{\pi}\Big(\frac23-\frac{\pi^2}{16}\Big)\,p_1\sin^2\varphi_{\rm AEE}.$$

The constant part of $\sin^2$ is the leak, and the rest is a $\cos2\varphi_{\rm AEE}$ term of the same size and opposite sign:

$$\delta p_0=\frac{2a}{\pi}\Big(\frac23-\frac{\pi^2}{16}\Big)\,p_1\simeq0.032\,a\,p_1,\qquad R\supset-\,\delta p_0\cos2\varphi_{\rm AEE}.$$

A toy with $\varepsilon\propto1+a\,s$ finds $p_0/p_1=0.017$ against the predicted $0.016$, while an efficiency in $\varphi_{\rm AEE}$ alone leaves $p_0$ at zero.

What follows from it:

- **$p_0\propto p_1$ bin by bin**, so the points on `P0VsP1/` lie on a line through the origin. The slope can drift slowly with $\eta_{\rm Proxy}$, because $a$ depends on the daughters' kinematics.
- **$\delta p_0$ is odd in $\eta_{\rm Jet}$**, as $p_1$ is, wherever $a$ is even (an $M_z$-symmetric setup, below). Pair symmetrization removes it exactly, which is why the story reports the even part; the every-bin mean of `NonSymmetrizedQA/` cancels it only as far as the two sides weigh alike.
- **No leak in $R_z$**: $\langle\cos\theta^*_z\sin\theta^*_z\rangle=0$, so $p^*_z$ is not reweighted, and $R_z$'s $p_0(\eta)$ stays flat.
- **$\Lambda$ against $\bar\Lambda$**: $p_1$ flips with $\alpha$, and so does $a$, because the charges swap cowboy and sailor at fixed geometry. $\delta p_0$ keeps its sign, so it survives the species average. On `P0VsP1/`, the $\bar\Lambda$ points move to the other side of $p_1=0$ at the same height, and the slope changes sign.
- **Field polarity** (a prediction): reversing $\vec B$ swaps cowboy and sailor, so $a$ flips while $p_1$ does not, and $\delta p_0$ flips. A true ring keeps its sign under both reversals (under $\Lambda\to\bar\Lambda$ because $R$ carries $1/\alpha$). The species comparison therefore cannot tell the leak from a ring, and the polarity split can.
- **Data against mixed events**: they share the $\Lambda$s, hence $a$. As far as they also share $p_1$, the leak cancels bin by bin in plot 4, and with it the $\chi^2/{\rm ndf}$ it causes. `P0VsP1/` shows directly whether the two slopes agree.

##### The line through the points

Plot 5 fits $p_0=C_0+C_1\,p_1$ to each sample's bins, with $\sigma_{y,i}$ and $\sigma_{x,i}$ the errors of $p_0$ and $p_1$ from the sine fit. With Gaussian errors on both coordinates, orthogonal-distance regression minimises

$$\sum_i\left[\frac{(x_i-u_i)^2}{\sigma_{x,i}^2}+\frac{(y_i-C_0-C_1u_i)^2}{\sigma_{y,i}^2}\right]$$

over the line and the unknown true abscissae $u_i$. The sum is quadratic in each $u_i$, and minimising over them leaves exactly

$$\chi^2=\sum_i\frac{(y_i-C_0-C_1x_i)^2}{\sigma_{y,i}^2+C_1^2\,\sigma_{x,i}^2}.$$

This is the effective-variance $\chi^2$ that ROOT's graph fit uses whenever a graph has $x$ errors. For a straight line it **is** orthogonal-distance regression, not an approximation to it (it approximates it only for a curved function, which it linearises at each $x_i$). Its minimum keeps $n-2$ degrees of freedom, so $\chi^2/{\rm ndf}$ still tests the model and sets the PDG scale. The $p_0$-$p_1$ covariance within each sine fit is neglected here: the constant and the odd sine are nearly orthogonal over the symmetric $\varphi_{\rm AEE}$ axis, and for the population-weighted fit their correlation is $-A_{\rm pop}/\sqrt2\approx+0.06$ (note 27). The fits of `Note27Checks/P0VsP1Curve/` include it.

What $C_0$ adds to plot 3 is set by the normal equations of the fit. With weights $w_i$, $C_0=\bar y_w-C_1\,\bar x_w$. Since $p_1$ is odd in $\eta_{\rm Jet}$, $\bar x_w=0$ whenever the weights are symmetric between $\pm\eta$, and then $C_0$ equals the every-bin inverse-variance mean of `NonSymmetrizedQA/`'s plot 3, with the same error. The leak is odd too, so that mean is already free of it **by symmetry**, and the pairing of plot 3 removes it **identically**, whatever the weights. The line frees $C_0$ of it **by construction**, which still holds where the weights are not symmetric (an offset $z_{\rm vtx}$ or an A/C difference makes $\bar x_w\neq0$). It also gives $\chi^2/{\rm ndf}$ without the odd trend that inflates the every-bin mean's, and the slope $C_1=\kappa a$ as a measurement in its own right. A toy with $a=0.5$ over eight slices gives the same value and error both ways, with $\chi^2/{\rm ndf}$ going from $409.5/7$ for the every-bin constant to $6.3/6$ for the line.

**The points curve, and a ring is what bends them.** The constant sees a ring with the response $c=r_0$, which falls with $p_1^2$ ([above](#what-the-sine-p_0-measures)). With $q_1=0$ and even fakes $E$ that do not depend on $\eta_{\rm Proxy}$ (note 27),

$$p_0=C_0+C_1\,p_1+C_2\,p_1^2,\qquad C_0=P_R+E,\qquad C_2=-\frac{\alpha^2}{6}\,P_R .$$

The curvature is small next to the leaks, which is why the points look like a line, but it is as large as the signal itself: a line through them returns an intercept low by about $P_R\tfrac{\alpha^2}{6}\langle p_1^2\rangle_w$, a few per cent with the jets and tens of per cent with the leading particles. Plot 5 keeps the line for now, and `Note27Checks/P0VsP1Curve/` fits the parabola and its constrained form ([below](#note27checks----the-checks-of-note-27)). Dividing each $p_0$ by its $r_0$ first does not help: it straightens the signal and bends the leak and the even fakes instead. Anything else even in $p_1$ is even in $\eta_{\rm Jet}$ too, so an even fake that grows towards the edges like $p_1^2$ fakes the curvature. Only odd functions of $p_1$ (a $C_3\,p_1^3$ term, say) can be added without assumptions.

##### The pair symmetrization, precisely

The story's constant (and `SymmetrizationQA/`'s, in the per-family folders) averages each slice with its mirror, $\tfrac12[y(+\eta)+y(-\eta)]$, with equal weights whatever the statistics of the two sides. That average is the even part of $y(\eta)$, identically: nothing is reweighted, and the odd part is removed exactly. Whether the odd part is the whole fake is a separate statement. Under $M_z$ ($\vec B$ is axial and normal to that mirror, so it survives it), a true ring is even in $\eta_{\rm Jet}$ for a symmetric collision system and parity-conserving production, while a fake is odd **only if the whole setup is $M_z$-symmetric**: the detector, the $z_{\rm vtx}$ distribution and the populations inside each slice. An A/C difference or an offset $z_{\rm vtx}$ gives the fake an even part, which the average keeps and only a control removes (the mixed events, as far as they reproduce it). It can also give a true ring an odd part, through an $M_z$-asymmetric response, which the average then removes along with the fake. So an odd trend in $p_0(\eta)$ is always detector-made, but the symmetrised $p_0$ is fake-free only as far as $M_z$ holds. The half-differences show the odd part; the even part of the fake shows only against a control, the mixed events or the template, which `TemplateCorrection/NoSubtraction/` sets beside the data ([its section](#templatecorrection----note-29s-template-correction)).

##### `Note27Checks/` -- the checks of note 27

```
ProofOfConcept/StreamlinedStory/<Selection>/<Species>/<Proxy>/SineFitQA/<System>/Note27Checks/
    CosineTerm/Canvas_q1VsEta              q1 of the fit with the cosine, each sample's chi2 against zero in its label
    CosineTerm/Canvas_SideTermVsEta        p0 - c0, against B q1/(2 - A_pop^2)
    CosineTerm/Canvas_BVsEta               B = 2<cos phi_AEE> of the candidates
    Response/Canvas_r0VsEta                r0 from the profile spread, against the perfect detector's
    P0VsP1Curve/Canvas_p0VsP1_<Sample>     the line, the parabola and the constrained fit, their numbers beside the frame
    P0VsP1Curve/Canvas_C0Comparison        the intercepts, and their in-peak Data - control against plot 4
    PopulationRatio/Canvas_RatioVsEta      (<R> - c0)/p1, against A_pop/2
    PopulationRatio/Canvas_ApopVsEta       A_pop = 2<sin phi_AEE>, a constant fitted per sample
```

Every check of note 27 that the existing outputs allow, in one place: the full ring, the main view's samples (Data and its control, Mix. Jet or Rand. Jet, InPeak and OutOfPeak, and in `RandomJet/` the mixed events beside them), and the main fits of plot 3. Each slice's profile is read once (`Note27SliceOf`), over the bins its fit uses. A prediction is drawn beside its measurement as an X of the same colour and fill, without an error bar: it shares its error with the measurement (the side term, through $q_1$) or carries a far smaller one ($A_{\rm pop}/2$, the perfect detector's $r_0$). The measured $r_0$ has none either, since the spread of a bin's candidates is known far better than any constant it multiplies here.

**The cosine term.** The fit $p_0+p_1\sin\varphi_{\rm AEE}+q_1\cos\varphi_{\rm AEE}$ (`kSineCosineModel`, in closed form) returns $q_1=\tfrac{3\pi}{4\alpha}\langle\sin\chi\tanh\eta_\Lambda\rangle$, zero with the proxy sides balanced and expected zero in mixed events, and its constant is the Fourier constant $c_0$ ([What the sine $p_0$ measures](#what-the-sine-p_0-measures)). The difference of the two constants, $p_0-c_0$, measures the side term directly, against its prediction $Bq_1/(2-A_{\rm pop}^2)$ with $A_{\rm pop}$ and $B$ of the slice's candidates. Its error is exact,

$$\mathrm{Var}(p_0-c_0)=\mathrm{Var}(c_0)-\mathrm{Var}(p_0),$$

because both fits are linear in the same bin means with the same weights, and the sine-only one is nested in the other. With $X=[X_r\,|\,x_c]$ and ${\rm cov}(y)=W^{-1}$, the covariance of the two estimates is $(X_r^{\rm T}WX_r)^{-1}X_r^{\rm T}WX\,(X^{\rm T}WX)^{-1}$, and $X_r^{\rm T}WX\,(X^{\rm T}WX)^{-1}$ only selects the shared parameters, so ${\rm cov}(p_0,c_0)=\mathrm{Var}(p_0)$. The measurement and its prediction share $q_1$, so their agreement tests the population weighting of the fit, not the noise. In toys with $B=0.15$ and $q_1=0.05$, the measured side term is $3.848\times10^{-3}$ against a predicted $3.846\times10^{-3}$, and its error matches the toys' spread.

**The response.** $r_0=\tfrac{\alpha^2}{3}\overline{{\rm Var}_b(R)}$, from the sums of $w$, $wy$ and $wy^2$ that a `TProfile` keeps per bin (`ProfileFitBins`, made unbiased with $N_{\rm eff}/(N_{\rm eff}-1)$), with the family's $\alpha^2$ (`PocCell::k`$\,=\alpha^2/3$). Projections of profiles add those sums as they are, so the spread survives the macro's projections of the $(\varphi_{\rm AEE},\eta_{\rm Proxy},{\rm mass})$ map exactly (checked to $10^{-15}$). Against it stands the perfect detector's $1-\tfrac{\alpha^2}{6}(p_1^2+q_1^2)$, with the amplitudes of the fit with the cosine, which toys with isotropic decays reproduce to $10^{-4}$. Where the two part, the detector has changed the response, and the variance form is the one to use.

**$p_0$ against $p_1$.** Three fits over each sample's slices (`FitNote27Curve`), with the error of $p_1$ and the covariance of $p_0$ and $p_1$ in each slice, through the effective variance

$$V_i=\sigma_{p_0,i}^2+s_i^2\,\sigma_{p_1,i}^2-2\,s_i\,{\rm cov}_i(p_0,p_1),\qquad s_i=\frac{dp_0}{dp_1}\Big|_i .$$

| Fit | Model | $s$ | What it reads |
|---|---|---|---|
| line | $C_0+C_1p_1$ | $C_1$ | the intercept of plot 5, with the covariance |
| parabola | $C_0+C_1p_1+C_2p_1^2$ | $C_1+2C_2p_1$ | $C_2/C_0$ against $-\alpha^2/6$ for a ring alone (zero for even fakes alone), and $P_R=-6C_2/\alpha^2$ |
| constrained | $C_1p_1+P_R\,r_0+E_0$ | $C_1$ | $P_R$ and $E_0$, with $r_0$ measured per slice, and their correlation |

Each model is linear in its coefficients, so each step is a linear fit with the weights $1/V_i$ of the step before, from $1/\sigma_{p_0}^2$ on, until no coefficient moves by more than $10^{-6}$ of its error. The steps reweight rather than differentiate $V_i$, so the result is not the exact minimum of the $\chi^2$ with $V_i$ in it, but the slopes are of order $10^{-2}$ and the difference is small: toys with the leading particles' amplitudes ($|p_1|$ up to 2.3) put it within $0.05\,\sigma$, with unbiased pulls of unit spread for all three fits. The constrained fit tells $P_R$ from a flat $E_0$ only through the variation of $r_0$ across the slices, so the two are strongly anticorrelated, and the correlation is shown. Neither it nor the parabola removes even fakes that vary like $r_0$ ([The line through the points](#the-line-through-the-points)). Each fit's numbers carry PDG-scaled errors where its $\chi^2/{\rm ndf}>1$, said next to its $\chi^2$. A toy with an injected ring, $P_R=0.03$, gives $P_R=0.030\pm0.008$ from both the parabola and the constrained fit, and $C_2/C_0=-0.093\pm0.019$ against $-0.094$.

`Canvas_C0Comparison` sets each sample's three intercepts side by side ($C_0$, or $P_R+E_0$: the level where $p_1=0$ and $r_0=1$), and their in-peak Data $-$ control (Mix. Jet, or Rand. Jet in `RandomJet/`) next to plot 4's even part of $\Delta p_0$. The pairing frees $p_0$ of the leak by symmetry and the intercepts do by construction, so the two agree where the leak is linear in $p_1$ and the ring even, up to the curvature a ring adds ([The line through the points](#the-line-through-the-points)). All are PDG-scaled, and each difference is in quadrature, as for every Data $-$ Mix. Jet.

**The population ratio.** By the Parseval identity of note 27, in each slice $\langle R\rangle=c_0+\tfrac12A_{\rm pop}\,p_1+\tfrac12Bq_1+\dots$, so where $A_{\rm pop}$ is the same in every slice, the ratio $(\langle R\rangle-c_0)/p_1$ is flat at $A_{\rm pop}/2$, and the $\tanh$ of $\langle R\rangle(\eta_{\rm Proxy})$ is the sine's amplitude times a constant. $\langle R\rangle$ is the plain mean over the same bins, and $c_0$ and $p_1$ come from the fit with the cosine. The ratio is drawn only where $|p_1|\geq2\sigma$, since near zero it is $0/0$. Its error has two parts, at first order:

- the bin means at fixed yields, which are independent, with $\langle R\rangle-c_0$ and $p_1$ both linear in them;
- the yields' own multinomial fluctuation, which moves $\langle R\rangle$ by the spread of the bin means between the bins, $\sum_i(n_i/N)(y_i-\langle R\rangle)^2/N$, and leaves $c_0$ and $p_1$ alone (a linear fit of a model that holds in every bin is unbiased whatever its weights).

The second part dominates, and $A_{\rm pop}/2$ shares it: the two agree more closely than the ratio's error bar, which is there to judge flatness. In toys the two parts together reproduce the spread of the ratio, as $2\sigma(\sin\varphi_{\rm AEE})/\sqrt N$ does that of $A_{\rm pop}$. `Canvas_ApopVsEta` tests the flatness on $A_{\rm pop}$ directly, with a constant per sample.

Two limits. Note 27 asks for $A_{\rm pop}$ against $\eta_\Lambda$, which these slices cannot give: it needs a $(\varphi_{\rm AEE},\eta_\Lambda)$ count map from the consumer. And a ring changes the yields as well (note 27, "A polarization acts like an efficiency"): in a toy with $P_R=0.03$, $A_{\rm pop}$ was no longer flat in $\eta_{\rm Proxy}$ ($\chi^2/{\rm ndf}=3.9$ for a constant), so with a ring in the data the flatness tests more than the detector.

**`BothHyperons` fits nothing here either** (note 29, T16; see [above](#proofofconcept----the-mass-peak-against-three-controls)). It has no `SineFitQA/` or `SineFitQA_Clean/`, so no `Note27Checks/` and none of the fits' `FreeFrequencyQA/`. Plots 1 and 2 fit nothing and stay its own. Plots 3 to 5, both twins, and their `<Proxy>/FreeFrequencyQA/` twins take every $p_0$, $\Delta p_0$ and $C_0$ from the $\Lambda$ and $\bar\Lambda$ values, combined by inverse variance, plain and PDG-scaled each with its own errors, and every pad says so: the even parts in the folder, the every-bin constants in `NonSymmetrizedQA/`. A combination has no $\chi^2/{\rm ndf}$ of its own, so the `_PDG` canvases have no quality panel for it, and the slope $C_1$ stays empty.

##### `RandomJet/` -- the same story against random directions

`RandomJet/` is the whole story again for the Default event selection, with random proxy directions as the control in place of the mixed events (`applyProxyDistortion`'s `forceRandJet`: isotropic in solid angle, then gated in $\eta$ like a jet). Its files carry `_forceRandJet` (`POC_RANDJET_TAG`) where the mixed events carry `_MixedEventProxies`: `ConsumerResults_<family>[_useRingZ]_forceRandJet_maxCent50.root` in OO, the same without the centrality tag in pp. Its odd columns are Rand. Jet, and every "Data $-$ Mix. Jet" reads "Data $-$ Rand. Jet". The single-borrow mixed events ride along as a **comparison** in `SineFitQA/` and `SineFitQA_Clean/`, never in plots 1 to 5: one more series on every parameter canvas, Data $-$ Mix. Jet beside Data $-$ Rand. Jet on `Canvas_DeltaR0` and `NonSymmetrizedQA/Canvas_DeltaR0VsEta`, and a third curve on `Canvas_EvenPartVsAbsEta`. A cell is drawn only where the OO random-direction file of its ring definition exists, since without it the folder would only repeat `Default/` (counted), and the selection takes its look from the `_forceRandJet` entry of `sysVariations` (warned and skipped without it). `EQD/` stays the Default selection's.

**What it shows.** A random direction $\hat t$ is drawn independently of the $\Lambda$s, from a distribution symmetric under $\hat t\to-\hat t$: the half-turn $\varphi\to\varphi+\pi$ together with $\eta\to-\eta$, which leaves the uniform azimuth and the symmetric $\eta$ gate unchanged. And $\hat n=\hat t\times\vec p_\Lambda/|\hat t\times\vec p_\Lambda|$ flips with $\hat t$. Two consequences follow. Both are exact in expectation, and **both hold for any detector**, since the acceptance acts on the $\Lambda$ and its decay, never on $\hat t$:

- **Integrated, or differential in any variable of the $\Lambda$ alone**: $E[\hat n\,|\,\Lambda]=0$ for every $\Lambda$, so $E[R\,|\,\Lambda,\hat p^*]=\tfrac{3}{\alpha}\,\hat p^*\cdot E[\hat n\,|\,\Lambda]=0$, and likewise for $R_z$, since $n_z$ flips too. The Rand. Jet columns of plots 1 and 2 vanish, and Data $-$ Rand. Jet is the data itself.
- **Differential in $\eta_{\rm Proxy}$**: the directions of the slice at $-\eta$ are the half-turns of those at $+\eta$, drawn with the same probability for the same $\Lambda$s. $\varphi_{\rm AEE}$ belongs to the $\Lambda$ and its decay and does not change, while $R$ changes sign, so the profile $R(\varphi_{\rm AEE})$ of one slice is minus that of its mirror, bin by bin, populations included. The sine's $p_0$ and $p_1$ are therefore both **exactly odd** in $\eta_{\rm Proxy}$, and the even part of Rand. Jet's $R_0$ is zero, slice pair by slice pair.

So Rand. Jet carries the kinematic sine of every slice, of the size of the data's (the toy of note 27 reproduced it with jets independent of the $\Lambda$s), and none of the even part. **Data $-$ Rand. Jet keeps the data's even part whole**: on `Canvas_EvenPartVsAbsEta` its curve lies on the data's, and plot 4, an even part, matches the data's InPeak on plot 3 within the errors Rand. Jet adds. What it does subtract is an odd part, which the pair symmetrization and the line through `P0VsP1/` remove anyway, and which is not even the data's own odd part, since random directions have no near-side correlation with the $\Lambda$s.

**What the mixed events remove instead.** A borrowed jet is not symmetric under $\hat t\to-\hat t$ at fixed $\Lambda$: it comes from the same mixing bin ($z_{\rm vtx}$, centrality, proxy $p_{\rm T}$), so its $\eta$ follows the event class, as the $\Lambda$s' $\eta$ does. That shared dependence gives the mixed events an even part, the share of the data's even part that the event class carries, which Data $-$ Mix. Jet removes and no random direction can. What neither removes is the share carried by the correlation of the own jet with its $\Lambda$s, in $\eta$ and on the near side in azimuth (note 26, "What mixing does not remove", and note 27, "What Data $-$ Mix measures").

**What it is good for.** Random directions are therefore no subtraction baseline for the differentially fitted $R$. They are a null reference, and a closure test of the chain: their even part must vanish whatever the detector does, so an even part of Rand. Jet inconsistent with zero points at the slicing, the mirroring, or an $\eta$ gate that is not symmetric, never at the physics.

> **TODO.** Point to the note section that derives the even part of each reference (own, borrowed, rotated and random jets), once it is written.

#### `EQD/` -- the qualifying-exam set

```
ProofOfConcept/EQD/<Species>/<Proxy>/
    Canvas_1_IntegratedR_OO               <R> of OO Data and Mix. Jet OO, InPeak and OutOfPeak
    Canvas_2_IntegratedR_pp               the same for pp
    Canvas_3_SummaryRCorrected_OO         the three estimates, OO
    Canvas_4_SummaryRCorrected_OOAndPp    the same frame, with pp beside OO
    PurityCorrectedQA/                    plot 4 over each system's peak purity (QA only)
    NonSymmetrizedQA/                     plots 3 and 4 and PurityCorrectedQA/, the sine column from every bin
    Rz/                                   the same set for R_z, and R against R_z (below)
```

The set shown at the qualifying exam (Exame de Qualificacao de Doutorado): the Default selection's full ring and, in `Rz/`, its $R_z$, for every species and proxy. No number in it is new. Every value is the story's own, from the same single-borrow files (`DrawStoryIntegrated`, `DrawStorySineP0`), so the two folders cannot disagree. For `BothHyperons` the sine column is plot 4's combination of the species, said so in the note.

- **Plots 1 and 2** are plot 1 of the story, one system each. Zero is not forced into the frame, which zooms onto the points: for the full ring it is no reference anyway, since every level carries the acceptance fake. For the even part of $p_0$, where zero is the reference, the same two plots are `TemplateCorrection/NoSubtraction/`'s `Canvas_3` and `Canvas_4` against Mix. Jet, and `Canvas_7` and `Canvas_8` against the template ([its section](#templatecorrection----note-29s-template-correction)). pp's windows are named after pp's own edges, which match OO's unless the run warned otherwise.
- **Plots 3 and 4** set three estimates side by side, each system against its own baselines, over the value/sigma strip. Nothing is ever subtracted across systems.

| Column | Estimate | Error |
|---|---|---|
| Data: InPeak $-$ OutOfPeak | $\langle R\rangle_P-\langle R\rangle_B$ of the data, integrated | quadrature, exact (disjoint regions) |
| InPeak: Data $-$ Mix. Jet | in-peak $\langle R\rangle$ of the data minus that of its mixed events, integrated | quadrature, over-covers negligibly (the same $\Lambda$s, $\rho\lesssim10^{-3}$) |
| Sine fits, InPeak: Data $-$ Mix. Jet | plot 4's $\Delta R_0$: in-peak, bin by bin, then its even part condensed | PDG-scaled |

The y axis reads $\langle R\rangle_{\rm Corrected}$: the baseline-subtracted ring, in $R$ units. **Nothing is corrected for purity or for the response.** The three columns of one system still compare, because all three are formed on the peak's candidates, so one $f_S$ dilutes them alike ([One dilution for every estimate](#one-dilution-for-every-estimate)). Their responses are close but not equal: the integrated differences respond with $3\langle u^2\rangle_P-k\,R_dR_f$, the sine offset with $c$, which for an ideal detector is $1-\tfrac{\alpha^2}{6}p_1^2$ per slice ([What the sine $p_0$ measures](#what-the-sine-p_0-measures)), and which the toys put between $0.8$ and $1.0$. "The same scale" therefore holds to about 10-20%. Across systems neither holds, since OO's and pp's purities and responses differ: a column of plot 4 compares each system with its own baselines, never OO's height with pp's.

**The build-up.** Plot 4 is plot 3 with pp added, two steps of one slide, so OO's points must not move between them. Horizontally they do not: `DrawPocPanels` keeps a value's slot even when it is empty, so plot 3 passes pp as missing and OO sits at the left slot of every column in both. Vertically they would, since both ranges (values and pulls) follow what is drawn, so `PocPanel::frameVals` holds values that enter the ranges without being drawn, and plot 3 gets pp's there. A key at the top left tells the systems apart by a plain circle, filled for OO and open for pp. Its height would move the frame too, so plot 3 lists OO alone but keeps the room of both rows (`PocPanelLook::keyRows`). The looks are the story's colours, one per estimate (the data's black, the mixed events' red, pp's azure), each with its own marker shape, filled for OO and open for pp.

**Sized for slides.** The main canvases take half the default left margin, and the summaries (plots 3, 4, 7, 8 and 9) also larger column labels, y title and pad title, with the note at the bottom right (room is kept for it under the points, as for the boxes at the top). These are a `PocPanelLook` of their own; every other canvas keeps the defaults.

**`NonSymmetrizedQA/`** redraws plots 3 and 4 and `PurityCorrectedQA/` with the sine column from `StreamlinedStory/`'s `NonSymmetrizedQA/` plot 4: the constant over every $\eta_{\rm Proxy}$ bin, without pairing, as shown at the qualifying exam. The two integrated columns are the same in both, so each canvas still holds the three estimates side by side. Plots 1, 2 and 9 and `Rz/` have no sine column, and are drawn once. The two sine values agree where the two sides of each pair weigh alike; the every-bin one carries the leak in its PDG scaling ([`NonSymmetrizedQA/`](#streamlinedstory----the-analysis-in-five-plots)).

**`PurityCorrectedQA/`** divides plot 4 by each system's bin-counting purity, $f_S=(N_P-s\,N_B)/N_P$ (`PocPurityPeak`), both values in the note. For the first column the division is exactly the sideband subtraction, $(R_P-R_B)/f_S=R_S-R_B$. The error adds the relative errors in quadrature, ignoring the counts that $f_S$ shares with the means. It brings OO and pp closer to one scale (the responses still differ), for reading magnitudes, not for showing.

##### `Rz/` -- the same set for $R_z$, and $R$ against $R_z$

```
ProofOfConcept/EQD/<Species>/<Proxy>/Rz/
    Canvas_5_IntegratedRz_OO              <R_z> of OO Data and Mix. Jet OO, InPeak and OutOfPeak
    Canvas_6_IntegratedRz_pp              the same for pp
    Canvas_7_SummaryRzCorrected_OO        the two integrated estimates, OO
    Canvas_8_SummaryRzCorrected_OOAndPp   the same frame, with pp beside OO
    PurityCorrectedQA/                    plot 8 over each system's peak purity (QA only)
    Canvas_9_SummaryRVsRz_OOAndPp         both rings' integrated estimates over their own responses
```

Plots 5 to 8 are plots 1 to 4 for $R_z$, from the story's plot 2, numbered on so that no canvas shares a name with the full ring's. Two things differ. Plots 5 and 6 keep zero in the frame: $R_z$'s fake is nearly zero by construction ([Why it is cleaner](#why-it-is-cleaner)), so zero is where the mixed events should sit. And the summaries hold the two integrated estimates only, since the sine is not fitted for $R_z$: $\langle R_z\rangle$ is kinematically flat in $\varphi_{\rm AEE}$ ([What is expected to vanish](#what-is-expected-to-vanish-and-what-is-not)). Their Data $-$ Mix. Jet column is in quadrature, as for the full ring, with $R_z$'s own per-$\Lambda$ correlation in place of $\langle\cos\zeta\rangle$ ([What to expect](#what-to-expect)).

**Plot 9** sets the two rings side by side on the only scale where they can agree: each integrated estimate of plots 4 and 8 over its own data's in-peak response, the [Corrections/](#corrections----kappa-and-the-corrected-ring) inversion as in the summaries,

$$P=\frac{R_P-R_X}{3\langle uv\rangle_P-k\,R_PR_X},\qquad k=\begin{cases}\alpha^2/3 & R\\ 0 & R_z,\end{cases}$$

with $X$ the sideband or the in-peak mixed events, and $3\langle uv\rangle_P=\kappa_z\langle n_z^2\rangle_P$ for $R_z$. The response must be the full one. $R_z/\langle n_z^2\rangle$ alone is its $\kappa_z=1$ shortcut, and against the raw $\Delta R$ it would leave both $\kappa_z$ and the full ring's $k\,R_PR_X$ in the comparison, the latter about $0.1$ at a fake of $0.8$. Both rings are filled on the same $\Lambda$s in the same windows, so one $f_S$ dilutes them alike: the y axis reads $P_R$ diluted by $f_S$, and there is no purity twin. There is no sine column either: $R_z$ has none, and the sine's response is known only slice by slice ($r_0$, `Note27Checks/Response/`), not for the condensed constant. In each column, each system's full ring stands beside its $R_z$, in the ring definitions' colours (grey and red, as in `Corrections/`), circles for $R$ and squares for $R_z$, filled for OO and open for pp.

Even with the responses divided out, the two agree only under a condition on the ring itself. For an aligned ring $\vec P=P_R\,\hat n$, per candidate $E[R]=P_R$ and $E[R_z]=P_z\,n_z=P_R\,n_z^2$, so

$$\frac{\langle R_z\rangle}{\langle n_z^2\rangle}=\frac{\langle P_R\,n_z^2\rangle}{\langle n_z^2\rangle},\qquad\text{against}\qquad\langle R\rangle=\langle P_R\rangle .$$

$R_z$ weighs the ring amplitude by $n_z^2=\sin^2\theta_\Lambda\sin^2\chi$, and the two agree where $P_R$ does not vary like that weight, i.e. where the ring has no quadrupole in $\chi$ aligned with the beam (`LongitudinalRing.tex`). A gap between the two rings on plot 9 is therefore a residual of either fake, or that quadrupole: the plot alone cannot tell which.

### `PerV0Subtraction/` -- the paired subtraction and the error it saves

```
PerV0Subtraction/<Family>/<Proxy>/{Integrated, VsMass, VsProxyPt, VsCentrality, VsEtaLambda}/
    Canvas_ErrorGain_*               g = sigma_paired/sigma_indep
    Canvas_Correlation_*             rho, beside its isotropic-decay prediction (mixed events)
    Canvas_Subtraction_*             <D> with sigma_paired (Integrated/: also with sigma_indep)
    Canvas_PopulationShift_*         <R>_Data - <R_own>, FakePairings only
    Canvas_TrueRingContamination_*   the fraction of a true ring the mixed events carry, mixed events only
```

Reads the consumer's `PerV0Subtraction/<Proxy>/`, booked only in the files of a proxy distortion. There $D=R_{\rm own}-R_{\rm dist}$ is filled V0 by V0, so its profile error already carries the $-2\,\mathrm{Cov}(R_{\rm own},R_{\rm dist})$ that a quadrature sum of two separate runs leaves out. The distorted ring is not booked again: each object pairs entry by entry with its `Ring/<Proxy>/` counterpart in the same file.

| `PerV0Subtraction/<Proxy>/` | `Ring/<Proxy>/` counterpart | Folder |
|---|---|---|
| `pRing{Own,Diff}Integrated` | `pRingObservableIntegrated` | `Integrated/` |
| `pRing{Own,Diff}VsMass` | `MassDependence/pRingObservableMass` | `VsMass/` |
| `pRing{Own,Diff}VsProxyPt` | `PtDependence/pRingVsProxyPt` | `VsProxyPt/` |
| `p2dRing{Own,Diff}VsProxyPtVsCentrality`, summed over $p_{\rm T}$ | `PtDependence/p2dRingVsProxyPtVsCentrality`, likewise | `VsCentrality/` |
| `pRing{Own,Diff}VsEtaLambda` | `EtaDependence/pRingObservableEtaLambda` | `VsEtaLambda/` |

Per bin, with $s^2_{\rm own}$, $s^2_{\rm dist}$ and $s^2_D$ the per-candidate variances over the $n$ shared entries (rebuilt from the "s" spreads, as everywhere in this macro):

$$\sigma_{\rm paired}=\frac{s_D}{\sqrt n},\qquad\sigma_{\rm indep}=\frac{\sqrt{s^2_{\rm own}+s^2_{\rm dist}}}{\sqrt n},\qquad\rho=\frac{s^2_{\rm own}+s^2_{\rm dist}-s^2_D}{2\,s_{\rm own}\,s_{\rm dist}},\qquad g=\frac{\sigma_{\rm paired}}{\sigma_{\rm indep}}=\sqrt{1-\frac{2\rho\,s_{\rm own}\,s_{\rm dist}}{s^2_{\rm own}+s^2_{\rm dist}}}.$$

$g$ is what the pairing alone buys, on one fixed set of candidates: below one wherever $\rho>0$, and $\simeq\sqrt{1-\rho}$ for equal spreads. `Integrated/` has one column per distortion file holding the folder, with its `_Redux` twin; the differential folders draw only the reduced set, one curve per distortion. $g$ and $\rho$ carry no error bar, because theirs needs fourth moments ($\sum R^2_{\rm own}R^2_{\rm dist}$ and the like) that the consumer does not book. In the normal approximation it would be $\sim(1-\rho^2)/\sqrt n$: negligible integrated, but not in the sparse bins of a differential folder.

#### What to expect

Every ring is a projection, $R=\frac{3}{\alpha}\,\hat p^*\!\cdot\vec e$, with $\vec e=\hat n$ for the full ring, $n_z\hat z$ for $R_z$ and $n_z\hat z_T$ for $R_z^T$, and the own and distorted rings of one $\Lambda$ share its $\hat p^*$. For a decay close to isotropic, $E[(\hat p^*\!\cdot\vec a)(\hat p^*\!\cdot\vec b)]=\tfrac13\,\vec a\cdot\vec b$ for any two vectors, so per $\Lambda$

$$\mathrm{Cov}(R_{\rm own},R_{\rm dist})=\frac{3}{\alpha^2}\,\vec e\cdot\vec e\,',\qquad\mathrm{Var}(R)=\frac{3}{\alpha^2}\,|\vec e|^2,\qquad\text{hence}\qquad\rho=\frac{\langle\vec e\cdot\vec e\,'\rangle}{\sqrt{\langle|\vec e|^2\rangle\langle|\vec e\,'|^2\rangle}} .$$

For the full ring $|\hat n|=|\hat n'|=1$, and $\rho=\langle\cos\zeta\rangle$ with $\cos\zeta=\hat n_{\rm own}\cdot\hat n_{\rm dist}$. For $R_z$ it is $\rho_z=\langle n_zn_z'\rangle/\sqrt{\langle n_z^2\rangle\langle n_z'^2\rangle}$ ([The longitudinal rings' overlap](#the-longitudinal-rings-overlap)). `ProxyDistortionQA/RingOverlap/<Proxy>/` books both for every distortion, and `Canvas_Correlation` draws the prediction beside the measured $\rho$. For $R_z^T$ every moment would carry $|\hat z_T|^2=\sin^2\theta_\Lambda$, which is not booked, so its prediction is a counted skip. The acceptance makes the decay anisotropic (that anisotropy is the fake itself), so $\rho$ may leave its prediction at that level.

The toy of the design discussion gives $\rho\simeq10^{-4}$ for the mixed events, hence $g\simeq1$: pairing buys nothing there, and quadrature was already right. A smudged proxy (0.02 rad) gives $\rho\simeq0.999$ and $g\simeq0.03$, a perpendicular one $\rho\simeq0$. The $\langle\cos\zeta\rangle$ of the mixed events grows with the proxy $p_{\rm T}$, which is why the differential folders exist.

#### The true-ring contamination

`Canvas_TrueRingContamination` reads the same overlap as a mean. Under the ansatz $\vec P=A\,\hat n_{\rm own}$ of a true ring anchored on the own jet (note 26), a ring sees $A\,\hat n_{\rm own}\cdot\vec e$ per candidate: $A$ in data and $A\cos\zeta$ in the mixed events for the full ring, $A\,n_z^2$ and $A\,n_zn_z'$ for $R_z$ and $R_z^T$ alike. The fraction of the true ring that the mixed events carry, and that Data $-$ MixedEv therefore subtracts, is

$$\lambda=\frac{\langle\hat n_{\rm own}\cdot\vec e\,'\rangle}{\langle\hat n_{\rm own}\cdot\vec e\rangle}=\langle\cos\zeta\rangle\ \ \text{(full ring)},\qquad\lambda_z=\frac{\langle n_zn_z'\rangle}{\langle n_z^2\rangle}\ \ (R_z,\ R_z^T).$$

$\lambda$ is a bias on the signal, where $\rho$ is about the error bars. The two share their numerator and coincide for the full ring, so there this canvas repeats the overlay of `Canvas_Correlation`: drawn anyway, it keeps one canvas with one meaning in every family. Every distortion column that books the overlap has it, so the integrated canvas has a redux twin, like the others. Both ratios take the numerator's standard error over the denominator, which [The longitudinal rings' overlap](#the-longitudinal-rings-overlap) shows to be safe. The canvas reuses this folder's reader, so it needs `doPerV0SubtractionQA` besides `doProxyDistortionQA`; a file without the folder is counted (as is any output from before the folder moved out of `EventMixingQA/`).

#### Closures

Per bin, before anything is computed, the three profiles must hold the same entry count, and $\langle D\rangle=\langle R_{\rm own}\rangle-\langle R_{\rm dist}\rangle$ must hold to $10^{-3}\,\sigma_{\rm indep}$. $D$ is filled in float, so rounding moves it by $\sim10^{-7}$ of $R$ per entry, while a broken pairing moves it by $\sim\sigma$. A bin that fails is left empty and warned about, so every run checks the consumer's pairing.

#### The population shift

$R_{\rm own}$ is filled only where the distorted proxy is valid: a target without a mixing partner, or an artificial proxy that fails its gates, drops out. So $\langle D\rangle$ estimates $\langle R_{\rm own}-R_{\rm dist}\rangle$ on that subset, not $\langle R\rangle_{\rm Data}-\langle R_{\rm dist}\rangle$, and `Canvas_PopulationShift` measures the difference, $\langle R\rangle_{\rm Data}-\langle R_{\rm own}\rangle$. The own-proxy entries are a subset of the Data run's (same events, same own proxy), so its error is the subset one of `PocMeanMinusSubsetMean`,

$$\mathrm{Var}=\frac{s^2_{\rm Data}}{N_{\rm Data}}+\frac{s^2_{\rm own}}{N_{\rm own}}-\frac{2\,s^2_{\rm own}}{N_{\rm Data}},$$

which is Barlow's $\sqrt{|\sigma^2_{\rm own}-\sigma^2_{\rm Data}|}$ for equal spreads. It is drawn for the FakePairings only, which name each mixed-event file's data sample. Against the proxy $p_{\rm T}$ it also needs the borrowed proxy in the own proxy's $p_{\rm T}$ bin, which mixing guarantees. Where the shift is consistent with zero, $\langle D\rangle$ with $\sigma_{\rm paired}$ can stand in for Data $-$ MixedEv.

#### Resampled columns

With $K$ borrows per target, $R_{\rm own}$ enters once per borrow, identically. It is then no subset of the Data run, and the profile spreads understate every error of a mean, by up to $\sqrt K$ for the $\Lambda$-common $R_{\rm own}$ (compare [What resampling does to the error bars](#what-resampling-does-to-the-error-bars), where only the small $|\vec\mu|^2$ part is common). These columns therefore keep $\rho$ and the closures only, and leave $g$, $\langle D\rangle$ and the shift empty. They are off the reduced set, so they appear on the full integrated canvases alone.

### `CompetingMassQA/` -- the K0S rejection, from a config pair

```
CompetingMassQA/<Family>/                      V0-level, full-ring families only
    Canvas_RemovedFractionVsMass               f vs m_ppi, one curve per source
    Canvas_RemovedMassK0Short                  m_pipi of the removed candidates
CompetingMassQA/<Family>/<Proxy>/              every family, longitudinal ones included
    Integrated/                                Canvas_Ring_*, Canvas_RejectionShift_*
    VsMass/                                    Canvas_Ring_<Source>_*, Canvas_RejectionShift_*
    VsPhiAEE/{LeftSideband,Peak,RightSideband}/
                                               Canvas_Ring_<Source>_*, Canvas_RemovedFraction_*, Canvas_RejectionShift_*
CompetingMassQA/CrossFamily/                   f vs m_ppi by hyperon selection, per source
```

The competing-mass window lives in the consumer (`analysisLevelCuts.compMassRejectionK0Short`) and is never re-typed here. Every number compares a config without the rejection to its sibling with it, as listed in `K0S_REJECTION_PAIRS` by the suffixes that follow the family (and ring) tag. Today that is `{"", "_K0sCompMassRej"}`: `ConsumerResults_JustLambda.root` against `ConsumerResults_JustLambda_K0sCompMassRej.root`, and `..._useRingZ` against `..._useRingZ_K0sCompMassRej`. When the rejection becomes the consumer default, the pair becomes `{"<the suffix that turns it off>", ""}` and nothing else changes. The pairs are read in Data and in every consumer-style reference (pp, MC) where both files exist.

The second file's candidates are a strict subset of the first's: the same events, the same proxies, and a V0 either falls in the window or not. Hence, bin by bin, and with no window needed:

- the **removed fraction** $f=(N_{\rm without}-N_{\rm with})/N_{\rm without}$, with the binomial error $\sqrt{f(1-f)/N_{\rm without}}$;
- the **removed candidates alone**: their $n$, $\sum R$ and $\sum R^2$ are the differences of the two runs' (`ComplementMoments`), so $\langle R\rangle_{\rm removed}$ is the ring of the K0S-like candidates, the reverse rejection, with its own standard error. The default configs get this control without any consumer change;
- the **rejection shift** $\langle R\rangle_{\rm without}-\langle R\rangle_{\rm with}$, with the subset error of `PocMeanMinusSubsetMean`. It equals $f\,(\langle R\rangle_{\rm removed}-\langle R\rangle_{\rm with})$, and its error is exactly that of these two disjoint pieces.

**The closure** runs before anything is drawn, on `CompetingMassQA/h2dMassVsMassK0Short` of both files. Summed over $m_{p\pi}$, the removed candidates must fill one contiguous run of $m_{\pi\pi}$ bins, emptied completely inside its two edge bins, which the window may cut. This is exact, since both runs read the same candidates. A pair that fails differs by more than the K0S window (a cut left on in the `doAnalysisLevelCuts` config, say), and is skipped with a warning. The log gives the outer edges of the run, which bracket the window as the data sees it; `Canvas_RemovedMassK0Short` draws it.

**What to look for.**

- `Canvas_RemovedFractionVsMass`: where in $m_{p\pi}$ the K0S sit, against the shaded peak and sidebands, which is where the rejection bites. No point means nothing was removed there (a fraction of exactly zero has no binomial error to draw).
- `VsPhiAEE/<Region>/`: the same per mass region, against $\varphi_{\rm AEE}$, from the consumer's five-bin map (its regions are assigned at fill time, so no bin straddles a window edge). The expectation is the walking peak of internal note 27: for a K0S taken as a $\Lambda$, $m_{p\pi}$ ties the "proton" to a decay angle, so the removed fraction should peak where $\cos\varphi_{\rm AEE}$ follows $\cos\theta_{\rm HEE}(m)$, moving with the region. `Canvas_Ring_<Source>` shows how much of $\langle R\rangle(\varphi_{\rm AEE})$ the removed candidates carry.
- `CrossFamily/`: the $\pi\pi$ hypothesis treats both daughters alike, so the removed counts should agree between $\Lambda$ and $\bar\Lambda$. Their fractions still differ through the $\Lambda$ and $\bar\Lambda$ yields under each bin, and through charge-dependent selection (the TPC $n\sigma$ of the proton-like daughter, for one).

The V0-level canvases are drawn for the full-ring families only, since a longitudinal sibling holds the same V0s. Every family, longitudinal or not, runs the closure on its own files.

### `TemplateCorrection/` -- note 29's template correction

```
TemplateCorrection/Gradation/<Species>/<Proxy>/          the corrections step by step, OO and pp26 side by side (stage M4)
    Canvas_1_Gradation_OO, Canvas_2_Gradation_OOAndPp (and their _10Resamples twins),
    Canvas_3_GradationOutOfPeak_OOAndPp, Canvas_4_Channels_OOAndPp
TemplateCorrection/Gradation/Combined/<Proxy>/           the same from both species, and Canvas_LambdaMinusAntiLambda_OOAndPp
TemplateCorrection/Redux/<Species>/<Proxy>/              the template method alone, OO and pp26 side by side (stage M7)
    Canvas_1A_Redux_OO, Canvas_1B_Redux_pp, Canvas_2_Redux_OOAndPp (and its _OutOfPeak twin),
    Canvas_3_RingAmplitude_OOAndPp, Canvas_4_RawRing_OO, Canvas_5_RawRing_OOAndPp
TemplateCorrection/Redux/Combined/<Proxy>/               the same from both species
TemplateCorrection/NoSubtraction/<Species>/<Proxy>/      the data beside its baselines, nothing subtracted, OO and pp26
    Canvas_1_MixedJet_OOAndPp, Canvas_2_MixedJet_InPeak_OOAndPp, Canvas_3_MixedJet_OO, Canvas_4_MixedJet_pp,
    Canvas_5_Template_OOAndPp, Canvas_6_Template_InPeak_OOAndPp, Canvas_7_Template_OO, Canvas_8_Template_pp
TemplateCorrection/NoSubtraction/Combined/<Proxy>/       the same from both species
TemplateCorrection/Inputs/<System>/<Species>/<Proxy>/    the template's inputs, made readable (stage M1)
    Occupancy/      Canvas_CellCounts, Canvas_CountsVs<Axis>
    LambdaSide/     Canvas_PopulationVsPhiAEE, Canvas_AzimuthalChannelVsPhiAEE, Canvas_PolarChannelVsPhiAEE, Map_SineAmplitude
                    PerAxis/Canvas_AzimuthalChannelBy<Axis>, LeakVsCellAxes/Canvas_<Parameter>Vs<Axis>
    PairSide/       Canvas_{Counts,CosChi,SinChi}VsEtaProxy, Canvas_CosChiVsEtaProxyByDeltaR,
                    Map_{Counts,CosChi,SinChi,CBar,CosChiMinusCBar}
    Closures/       Canvas_Identities, References/Canvas_CosChiVsEtaProxy, References/<Ref>/Map_*
    SelfProxy/      Canvas_ClassFractions, Canvas_RingByClass, Canvas_RingOddPartByClass
TemplateCorrection/Template/<System>/<Species>/<Proxy>/  steps 1 to 3 (stage M2), <Region>: InPeak, OutOfPeak
    PerSlice/Canvas_EtaSliceXX_<Region>, Canvas_{p0,p1,q1}VsEta_<Region>, Canvas_DeltaP0VsEta_<Region>,
    Canvas_EvenPartVsAbsEta_<Region>, OddPartClosure/, Populations/, Channels/, Integrated/,
    RingShare/Canvas_{RingShareVsAbsEta,ResponseVsEta}_<Region>
TemplateCorrection/Baselines/<System>/<Species>/<Proxy>/ the analytic references against their wagons (stage M2)
    Canvas_{p0VsEta,EvenPartVsAbsEta,OddPartVsAbsEta}_<Ref>_<Region>, RotatedResponse/Canvas_ResponseVsEta_<Region>
TemplateCorrection/Closures/<System>/<Species>/<Proxy>/  each reference against its own template (stage M3)
    References/<Ref>/Canvas_{p0VsEta,EvenPartVsAbsEta,OddPartVsAbsEta}_<Region>, Canvas_ClosureSummary_{Even,Odd}Part
TemplateCorrection/Closures/SpeciesNullTest/<System>/<Proxy>/Canvas_EvenPartVsAbsEta_<Region>
TemplateCorrection/NearFar/<System>/<Species>/<Proxy>/   T22 (stage M3)
    Canvas_NearMinusFar_<Parameter>, Marginals/, Pulls/, Canvas_AnglesByDeltaR
TemplateCorrection/CellRefinement/<System>/<Species>/<Proxy>/  T39, T43, T55 (stage M3)
    Canvas_ShiftOfTemplateEvenPart, Canvas_RingShareByCells, Canvas_SelfTerms
TemplateCorrection/CellRefinement/OO/<Species>/<Proxy>/AbsolutePhi<N>/Canvas_Shifts, Canvas_Identity
TemplateCorrection/CellRefinement/OO/<Species>/<Proxy>/ZVtx<N>/   T68: the canvases above on the PVz wagon, and LambdaSide/
TemplateCorrection/Breakdown/<System>/<Species>/<Proxy>/ T21, second half (stage M3)
    Shares/Canvas_Shares_<Region>, OddEven/Canvas_{Even,Odd}PartVsAbsEta_<Region>, Note27/Canvas_Q1OverP1VsEta_<Region>
```

The procedure of note 29's appendix A, from the consumer's `TemplateInputs/` (see [its section](#templateinputs)). `<System>` is the story's: `OO`, the centrality-selected files of the wagon, and `pp`, those of `ppRefDir` (pp26). `<Species>` is `Lambda` or `AntiLambda`, never both at once, since the two species' sines cancel in one fit (note 29, T16). Every canvas compares several consumer outputs or computes something from them; no consumer object is redrawn as it is. `Gradation/`, `Redux/` and `NoSubtraction/` alone put both systems on each canvas, so they have no `<System>` level; they come first in the file.

**The engine.** `LoadTemplateSide` reads `hnLambdaSide` or `hnPairSide` into dense arrays per mass region and cell, in one pass over the filled bins; the sparse is read, never cloned, and the cell axes can be merged in the same pass. `EvaluateTemplate` then evaluates the template for any pair side, in moment sums:

$$T(s,b)=\frac{\sum_k\bigl[W^{\cos}_k(s)\,S^{\mathcal C}_k(b)+W^{\sin}_k(s)\,S^{\mathcal S}_k(b)\bigr]/N_k}{\sum_kn_k(s)\,N_k(b)/N_k},$$

with $N_k(b)$, $S^{\mathcal C}_k(b)$ and $S^{\mathcal S}_k(b)$ the $\Lambda$ side's counts and channel sums, $N_k$ their total over $\varphi_{\rm AEE}$, and $n_k(s)$, $W^{\cos}_k(s)$ and $W^{\sin}_k(s)$ the pair side's counts and $\cos\chi$, $\sin\chi$ sums. The denominator is the count the factorization predicts in $(s,b)$. The pair side is the data's own (the template), a reference's own (its closure), or the analytic one of a uniform relative azimuth, where $\gamma$ becomes $\bar C$ and $\sigma$ zero: with the data's counts for the rotated own jet, with the mixed file's for the mixed events, and with counts proportional to $N_k$ for the random directions.

**The C table.** $C(\eta_\Lambda,\eta_t)$, the mean of $\cos\chi$ over a uniform relative azimuth (note 29, eq. kernel), by the midpoint rule over 4096 values of $\Delta\varphi$, as `kernelCheck.py` (no point at $\Delta\varphi=0$). $\bar C$ averages it over each $(\eta_\Lambda,\eta_{\rm Proxy})$ bin rectangle on an $8\times8$ grid; the bin centre alone would err by up to $7\times10^{-3}$. The rectangles are the sparse's own bins, so the table follows any binning. The first table checks $C$ against note 29's table and its two parities, in the log.

**What `Inputs/` shows.**

- `Occupancy/`: the candidates per cell, with the self-term $K/N$ and the smallest cell in the note (T37: every candidate enters its own template with weight $1/N_k$). A smaller sample, pp26 above all, is checked against it here. The note also gives the candidates outside every cell, axis by axis (one in two flows counts in both). Every cell axis closes with a catch-all bin, so a flow is a bug of the consumer's binning: it is warned about, with the axes in the log (T57, T60).
- `LambdaSide/`: the fake vector of the cells. `LeakVsCellAxes/` fits $p_0+p_1\sin\varphi_{\rm AEE}$ to $\langle\mathcal C\rangle$ per bin of each cell axis, and gives the plain $\langle\mathcal S\rangle$ and the population's $A_{\rm pop}$ and $B$ (the definitions of `Note27Checks/`): how the leak depends on each cell variable. Against $\Delta R_{\rm own}/R$, this is the near/far test summed over the other cell variables, which mixes compositions; the test itself comes with the near/far stage. `Map_SineAmplitude` fits the same per $(\eta_\Lambda,p_{\rm T})$ cell. These small projections take every error from the mass region's variances (see "Pooled variances" below). An axis with a catch-all bin is drawn as labelled bins, here and wherever a cell axis is drawn.
- `PairSide/`: the projection. `Map_CosChiMinusCBar` is what the own jet carries beyond a uniform relative azimuth, and `Canvas_CosChiVsEtaProxyByDeltaR` bounds what a true ring, $A\langle\cos\chi\rangle$, can add to a near/far difference.
- `Closures/Canvas_Identities`: what must hold exactly, with its largest departure, also in the log (a failure is warned about):
  - the $\Lambda$ side's $N_k$ against the pair side's $\sum_sn_k(s)$, cell by cell (one pass in the data);
  - the $\Lambda$ side's $N(\varphi_{\rm AEE})$ and the pair side's $n(\eta_{\rm Proxy})$ against the AEE profile's entries, summed over the other axis;
  - the AEE profile's two parts against the profile, bin by bin, in units of its error;
  - the rotated jet's pair-side counts against the data's, per cell and $\eta_{\rm Proxy}$ bin, since the rotation keeps $\eta_t$;
  - the analytic random template odd in $\eta_{\rm Proxy}$.
- `Closures/References/`: $\langle\cos\chi\rangle$ of the data and its references against $\eta_{\rm Proxy}$, beside $\bar C$ on the data's cells (T10). For Rand. and the rotated jet, whose relative azimuth is uniform, the maps of $(\langle\cos\chi\rangle-\bar C)/\sigma$ and $\langle\sin\chi\rangle/\sigma$, whose means and RMS are in the titles (expected 0 and 1), over the bins of 30 pairs or more (`kTemplateMinPairsForPullStats`): below a few tens of pairs, a bin's own $s/\sqrt N$ is itself noisy and the pulls grow tails. Those bins stay on the maps. A half-filled $\eta_{\rm Proxy}$ bin at the acceptance's edge also departs, as $\bar C$ averages over the whole rectangle (T58): since the consumer's `axisEta` has 40 bins, $\pm0.5$ and $\pm0.9$ are bin edges. A departure of the rotated jet's measures the rectangle average on real kinematics. For Mix., only uniform at first order, the departure itself (note 26).
- `SelfProxy/`: the candidate's daughters in its proxy (T13), read off `TemplateChecks/SelfProxy/`. The failure mode's signature is the odd part, $\frac12[\langle R\rangle(\eta>0)-\langle R\rangle(\eta<0)]$, per class. Class 3 need not vanish, as the leading particle's direction is at the primary vertex.

The two-channel residual (`TemplateChecks/<Proxy>/hTwoChannelResidual`) is a line in the log per file and proxy, warned about only for entries beyond its axis: the consumer's $\pm10^{-5}$ is some 20 float roundings at $|R|\approx3/\alpha\approx4$, and a sound fill shows a few (T59).

**Reading a prediction.** Every prediction (the template, an analytic baseline) is read on the profile it predicts, slice by slice, with that profile's bins and weights: its value in each fitted bin, the slice's $\eta_{\rm Proxy}$ bins merged with the predicted counts, then the same closed-form fits ($p_0+p_1\sin\varphi_{\rm AEE}$, and with $q_1\cos\varphi_{\rm AEE}$ for $q_1$). The fitted constant is then the same linear functional of both, so $p_0^{\rm data}-p_0^{\rm tmpl}$ is the fit of the difference, and a predicted fake cancels exactly, sine-shaped or not. Fitted with its own weights, the template would weigh a non-sinusoidal fake differently and leave a residual. The pairs are condensed with the profile's errors too. The slices are the story's (`PocEtaSlices` of the all-candidates map, or of the peak's where that is not booked).

**Errors.** A prediction's own errors come from 50 replicas of its inputs (fixed seed; the error of an error is then 10%): each populated (cell, bin) of both sides has its count moved by $\sqrt N$ and its means by their standard errors, independently, and the whole chain (template, fits, pairing, constants) is redone. They keep the correlation between the slices, which share one $\Lambda$ side, and leave out the covariance of the two channels within a cell, which is not booked. A difference (Data $-$ template) adds them in quadrature to the data's PDG-scaled error. This is conservative, since the two share candidates (T30); subsamples remain the route to the full covariance (T38). On such a canvas the box's "PDG" error is the total. A prediction's constant carries the replicas' error, and its $\chi^2$ is that of its points around it with those errors: a measure of flatness, not a test, since its slices are correlated.

**What `Template/` must show** (per mass region):

- `Canvas_EvenPartVsAbsEta`: the pair averages of $p_0$ for the data, the template and Data $-$ template. Data $-$ template's constant is the estimator of note 29, eq. template: the response of the constant to every true polarization, plus whatever breaks the template's hypotheses. Its value is also in the log. Expected 0 in the sideband (T33) and, if the vacuum has no polarization, in pp26.
- `OddPartClosure/` (T28): the template predicts the whole profile, so it must reproduce what carries no signal: the odd part of $p_0$, $p_1$ and $q_1$. `Canvas_RelativeMiss` gives each miss over the data's value. The toy's jet-aware efficiency missed by up to 5.6%, and the data measure the odd part to 2-3%.
- `Populations/` (T20): $B$ and $A_{\rm pop}$ per slice from the data's entries, from the template's predicted counts (the denominator of $T$), and from Mix. and Rand. The data's $B$ varies with $\eta_{\rm Proxy}$ while the references' does not: the template must reproduce the data's variation, which is its factorization at the level of the populations.
- `Channels/` (T27): the polar part's even part is an estimator free of the azimuthal fake (for an efficiency blind to the jet and balanced proxy sides), and the template's polar even part is its closure, expected near zero. Data $-$ template on the azimuthal part sits beside it. Compare within a channel, not across: the two weight the signal by $\cos^2\chi$ and $\sin^2\chi$, so their ratio measures the polarization's shape.
- `Integrated/`: the plain $\langle R\rangle$ of the data and the template over every fitted bin, the template weighted by the data's candidates: a second reading, since the template predicts the odd part too.
- `RingShare/` (T26): the fraction of a ring $A\,\hat n_{\rm own}$ the template carries: each cell's channels replaced by its own pairs' mean $\cos\chi$ and $\sin\chi$ (first order, isotropic decays), condensed with the data's weights, so the measured even part reads $A$ times one minus it. With cells of the $\Lambda$ alone it is tiny (below $5\times10^{-4}$ in note 29's toy); a cell axis that ties the candidate to its proxy, $\Delta R_{\rm own}/R$, raises it (13-16% in the toy with four bins; 16-17% for the jets and 6% for LeadP in the first OO and pp26 data). `CellRefinement/Canvas_RingShareByCells` gives it for every binning (T55).

  It is the plain mean's share, though, and the estimator is a constant fitted with a sine. `Canvas_ResponseVsEta_<Region>` (T70) gives what a ring of unit amplitude adds to each constant, per slice, for isotropic decays: $r_0$ to the data's, $\lambda_{\rm tmpl}$ to the template's, and $\rho=r_0-\lambda_{\rm tmpl}$ to Data $-$ template's. A candidate's profile moves at first order by $A[2\cos^2\chi\sin^2\Delta-4\cos\chi\sin\chi\,t\sin\Delta\cos\Delta+\sin^2\chi(2t^2\cos^2\Delta+1-t^2)]$, with $\Delta=\varphi_{\rm AEE}$ and $t=\tanh\eta_\Lambda$, and its bin's count by the factor $1+\alpha A\frac{\pi}{4}(-\cos\chi\sin\Delta+\sin\chi\,t\cos\Delta)$, which reweights the kinematic sine. The data's profile takes both with its candidates' own angles, the template with the cells' ($c_k$, $e_k$: a cell's mean $\cos\chi$ and $\sin\chi$ over all its pairs, read with the slice's $\gamma_k(s)$ and $\sigma_k(s)$). Both are fitted on the data's bins with its weights, as the measurement is. With uniform weights the constants are closed,
  $$r_0=1-\tfrac{3\pi^2}{32}\bigl(\langle\cos\chi\rangle_s^2+\langle\sin\chi\,t\rangle_s^2\bigr),\qquad \lambda_{\rm tmpl}=\langle\gamma c+\sigma e\rangle_s-\tfrac{3\pi^2}{32}\bigl(\langle\gamma\rangle_s\langle c\rangle_s+\langle\sigma t\rangle_s\langle e\,t\rangle_s\bigr),$$
  and one candidate per cell gives $\lambda_{\rm tmpl}=r_0$. The data's weights follow ${\rm Var}(R)$, which the decay modulates in $\Delta$ (in the toy below, the weights' mean $\cos2\Delta$ is 0.14-0.20), so they move the constants through the $\cos2\Delta$ parts: in a toy with full 3D decays (`note29/ringResponseCheck.py`), $\rho$ falls by 5-7% against uniform weights, and the macro's response matches the toy's to $10^{-4}$ for $\lambda_{\rm tmpl}$ and $4\times10^{-3}$ for $r_0$ (the pair side holds no sum of $\cos\chi\sin\chi$, taken from the cells' means; it enters through $\sin2\Delta$ only). The dashed curve is $\rho$ with uniform weights.

**What `Baselines/` must show.** Each analytic reference against its wagon, $p_0$ per slice and the even part, with the wagon's weights:

- `RotatedJet`: $\gamma=\bar C$ with the data's counts. Its wagon keeps the own jet's $\eta$ and $p_{\rm T}$, so the two must agree: the closure of the factorization on a reference whose answer is known.
- `RandomJet`: counts proportional to $N_k$, so the analytic one is exactly odd; the wagon's must be odd within its errors.
- `MixedJet`: the mixed file's own counts and $\Lambda$ side; the difference is the mixing's second-order departure from a uniform relative azimuth (note 26).
- `RotatedResponse/`: $\lambda^{\rm rot}_s$ (note 29, eq. rotconstant), $r_0$ and $r_0-\lambda^{\rm rot}_s$, the response of Data $-$ rotated to a ring, for a perfect detector, from the pair side and $\bar C$ ($\langle n_\rho\rangle=\langle\sin\chi\rangle\tanh\eta_\Lambda$ at the cell's centre). Needed only to read Data $-$ rotated as a polarization.

**What `Closures/` must show** (note 29, tab. closure).

- `References/<Ref>/`: each reference (Mix., Rand., the rotated jet) against its own template, built from its own two sides and read with its own weights. These references know nothing of the decay, so the template must close on them whatever the efficiency does near the jet: zero within errors in every part, even and odd. A failure points at the machinery or at the factorization itself, never at a jet-aware efficiency. `Canvas_ClosureSummary_{Even,Odd}Part` condenses all of them.
- `SpeciesNullTest/`: Data $-$ template for $\Lambda$ and $\bar\Lambda$, and their difference. A polarization from the jet's vorticity is the same for both, while the odd fakes flip with $\alpha$ (note 29, sec. 8.4), so a residual fake that keeps the flip shows in the difference.
- The sideband closure (T33) is `Template/`'s `_OutOfPeak` canvases: the cells carry the mass region, so the background has its own $\Lambda$ side.

**What `NearFar/` must show** (T22, the main data-driven test of the template's hypothesis). The cells without $\Delta R_{\rm own}/R$, split by it: per cell and $\Delta R$ bin, the leak's parameters of `LeakVsCellAxes/`; per near bin, their cell-by-cell difference to the far bin, condensed over the cells.

*Pooled variances.* Every error of a single cell comes from the mass region's variances: per $\varphi_{\rm AEE}$ bin for the sine fit of $\langle\mathcal C\rangle$, over every bin for $\langle\mathcal S\rangle$, and those of $\sin$ and $\cos\varphi_{\rm AEE}$ for $A_{\rm pop}$ and $B$ (`TemplatePooledVariance`). A bin's own variance would not do: a sparse cell holds a few candidates per bin, $1/s^2$ of two or three values has no finite mean, and since $\mathcal C$ is skewed ($\sin\theta^*$ piles up near 1), $s$ correlates with the mean and the weighting biases $|p_1|$ by an amount that depends on the count. A toy of 32 bins gives pulls of $p_0$ with an RMS of 21 and $|p_1|$ high by 11% at three candidates per bin, 1.1 and 0.8% at thirty. The first OO and pp26 outputs, made with the cells' own variances, showed exactly that: $\chi^2/{\rm ndf}$ of hundreds, the condensed differences pinned by a few sparse cells. With the pooled variances the weights no longer depend on a cell's own sample, at the price of ignoring how the within-bin variance changes between cells (with the $\sin\theta^*$ acceptance, smoothly in $p_{\rm T}$).

- `Canvas_NearMinusFar_<Parameter>`: zero within errors for an efficiency blind to the jet. The expected sensitivity on $p_0$ in OO is about $4\times10^{-4}$. A non-zero difference means an efficiency that knows where the jet is (through the track density in its core, or the candidate's daughters in the proxy), or physics that is not symmetric about the jet.
- `Marginals/` and `Pulls/`: where in $p_{\rm T}$ and $\eta_\Lambda$ a difference comes from, and whether the cells agree on it (pulls of unit width).
- `Canvas_AnglesByDeltaR`: a true ring adds $A\langle\cos\chi\rangle$ to $\langle\mathcal C\rangle$, so the own pairs' mean angles per $\Delta R$ bin bound what a ring can contribute to a near/far difference.

The template already resolves $\Delta R$ (a cell axis on both sides), so an efficiency that knows the jet only through $\Delta R$ is absorbed; `CellRefinement/` shows whether that axis matters.

**What `CellRefinement/` must show** (T39, T43, T68).

- `Canvas_ShiftOfTemplateEvenPart`: the template's paired even part with coarser cells minus the nominal one: the phase $u_\Lambda$ halved and dropped, $\Delta R$ dropped, $p_{\rm T}$ and $\eta_\Lambda$ halved, and $\Delta R$'s first two bins merged (what its innermost edge resolves: the jet's core against its edge). The coarse cells are sums of the nominal ones, so one replica of the nominal sides is merged into every binning and the shifts carry only what the binning changes. A variable whose merging moves nothing is resolved by the nominal cells; `Canvas_SelfTerms` gives each binning's $K/N$ (too fine: the self-term grows).
- `Canvas_RingShareByCells` (T55): `RingShare/`'s fraction for the nominal cells and every coarser binning, also in the log. A shift above is the leak the coarser cells miss minus $A$ times the share they no longer carry, so the shares, with $A$ from the measurement, split the two. Together with `NearFar/`, it decides whether $\Delta R_{\rm own}/R$ stays a cell axis: kept, it resolves any leak that depends on it and carries its share of the ring; dropped, the opposite.
- `AbsolutePhi<N>/` (OO, wherever the refinement wagon ran, against the bare nominal file of the same species): both files are brought to their common phase bins, the absolute bins folded by sector and the nominal ones merged. The sector equivalence, $T_{\rm abs}-T_{\rm abs,\,folded}$, is what the sector fold assumes away; the intra-sector resolution, $T_{\rm nom}-T_{\rm nom,\,merged}$, what the finer phase bins resolve; their difference is the total. `Canvas_Identity`: the two folded files must hold the same candidates in every cell (float rounding at the bin edges may move a few), and a larger difference is warned about. The fold counts (18 and 1) are hardcoded until the phase axis title states them.
- `ZVtx<N>/` (OO, wherever the PVz wagon ran, on its own data): the canvases above with $z_{\rm vtx}$ in the cells, whose `PVz N-->1` column is what the nominal cells miss of the leak's PVz dependence, and `LambdaSide/` (as in `Inputs/`), whose `LeakVsCellAxes/` shows that dependence per PVz bin. A PVz-driven fake is odd in $\eta_{\rm Proxy}$ at full size (the A and C sides swap under $z\to-z$) and reaches the even part only through what breaks that mirror, so the column should stay within the odd part's closure (`OddPartClosure/`) times the even/odd ratio. If it does not, the 4-bin PVz cells become the default.

**What `Breakdown/` must show** (T21, the breakdown of a system's result).

- `Shares/`: the three shares of eq. Esplit, measured from the references (Mix., the rotated jet, the data) and predicted by their templates: $E_{\rm class}$, $E_\eta$, $E_{\rm azim}$ and their sum, the data's even part. $E_{\rm azim}$ holds the ring's $(r_0-\lambda^{\rm rot})P_R$ besides the fake; its template prediction holds the fake alone.
- `OddEven/`: the odd and even parts of $p_0$ for the data and every wagon.
- `Note27/`: $q_1/p_1$ per slice where $|p_1|\geq2\sigma$ (QA only: no cut on significance enters an estimator).

**What `Gradation/` must show** (the corrections step by step, in `EQD/`'s look). One column per correction, OO filled and pp26 open; `Canvas_1` keeps pp26's slots empty within its frame, so the build-up to `Canvas_2` does not move the points. Every value is the paired, condensed even part of $p_0$ in the peak, with its PDG-scaled error. Data $-$ wagon is formed slice by slice, the errors in quadrature (separate runs), then paired and condensed; the analytic and template columns add the replicas' spread. Each column removes one more share of the even fake (note 29, tab. keeps):

| Column | Removes | Expected |
|---|---|---|
| Data | -- | $E_{\rm azim}+E_\eta+E_{\rm class}$, and the signal's response |
| Data $-$ Rand. Jet | nothing | Data, within the wagon's errors: the random direction's analytic template is exactly odd |
| Data $-$ Mix. Jet | $E_{\rm class}$ | the story's plot 4, the same even part |
| Data $-$ Rotated Jet | $E_{\rm class}+E_\eta$ | |
| Data $-$ Rotated Jet (analytic) | the same | the wagon's column, within errors |
| Data $-$ template | all three | the signal's response; zero in pp26 if the vacuum polarizes nothing |

So pp26 must close in on zero step by step, and OO need not.

- `Canvas_3_GradationOutOfPeak_OOAndPp`: the same in the sideband, where Data $-$ template is the closure on the background (T33): zero in both systems.
- `Canvas_4_Channels_OOAndPp`: the two parts of `Template/Channels/`, one panel each, compared within a channel only (T27).
- The `_10Resamples` twins: the Mix. Jet column from the resampled wagon, as in the story.
- `Combined/`: the same canvases from the two species' values, their inverse-variance mean (the candidates are disjoint), never from a fit of a combined histogram (T16). A fake that flips with $\alpha$ partly cancels in the combination, so the steps are read on each species. `Canvas_LambdaMinusAntiLambda_OOAndPp` gives every column's species difference, the errors in quadrature: a polarization of the jet's vorticity is the same for both species, so what survives in a column is a fake that flips with $\alpha$ and is not yet removed (note 29, sec. 8.4). Its template column is `Closures/SpeciesNullTest/` condensed.

**What `Redux/` must show** (T67, the template method alone, in `Gradation/`'s look). Every value is the paired, condensed even part of $p_0$, as in `Gradation/`.

- `Canvas_1A_Redux_OO`, `Canvas_1B_Redux_pp`: one system, Data, the template and Data $-$ template, InPeak filled and OutOfPeak open. OutOfPeak's Data $-$ template is the closure on the background (T33), so it should be zero.
- `Canvas_2_Redux_OOAndPp`: the same three columns InPeak, OO filled and pp26 open; `_OutOfPeak` its sideband twin.
- `Canvas_3_RingAmplitude_OOAndPp`: InPeak, OO filled and pp26 open. The Differential Ring Method's amplitude, $A=(D-T)_{\rm even}/\bar\rho$, with $\bar\rho$ the pair averages of $\rho$ condensed over the same points with the same weights (`TemplateRingAmplitude`), so $A$ is the amplitude of the ring that would leave the measured constant. Beside it, the longitudinal ring's $\langle R_z\rangle/(3\langle uv\rangle)$ (the $R_z$ wagon, `CorrectRing` with $k=0$), with no reference subtracted. Both are InPeak, so both are diluted by the background under the peak, and $A$ is first order and for a perfect detector. The log gives $A$, $\bar\rho$ with the data's and with uniform weights, and $R_z$'s value, raw and over $3\langle uv\rangle$, per region.
- `Canvas_4_RawRing_OO`, `Canvas_5_RawRing_OOAndPp`: `Canvas_3`'s two numbers before either is divided by its response, InPeak. On the left $\langle R_z\rangle$; on the right Data $-$ template (the third column of `Canvas_1A`), labelled STAR-like. Each panel has its own $y$ range, in scientific notation, on purpose: the two respond to a ring differently ($3\langle uv\rangle$ against $\bar\rho$), so a shared scale would suggest the comparison that only `Canvas_3` makes. Their value/sigma strips do share one range, since a pull has the same unit in both. `Canvas_4` is OO alone within pp26's frame, and `Canvas_5` adds pp26: a build-up, as in `Gradation/`.

`Canvas_1`, `Canvas_2`, `Canvas_4` and `Canvas_5` correct nothing for the ring the template carries; `Canvas_3` does.

**What `NoSubtraction/` must show** (the data beside its baselines, nothing subtracted, in `Redux/`'s look). Every value is the paired, condensed even part of $p_0$ of one sample on its own, PDG-scaled, as in `Gradation/`; the data's is `Gradation/`'s Data column, the same number. These are the integrated ring's plots redone for the even part of $p_0$: `Canvas_1` takes the four columns of the story's plot 1 ([`StreamlinedStory/`](#streamlinedstory----the-analysis-in-five-plots)), and `Canvas_3` and `Canvas_4` are [`EQD/`](#eqd----the-qualifying-exam-set)'s plots 1 and 2. Unlike `EQD/`'s, zero is always in the frame, since here it is the reference. The pairing removes the odd fake exactly, so what is left of the fake is its even part ([The pair symmetrization, precisely](#the-pair-symmetrization-precisely)), and that is what a baseline measures. If a baseline's even part is consistent with zero, subtracting it moves the data's value by nothing and only adds its error in quadrature.

Each canvas comes once per baseline, `<Base>` in its name:

| `<Base>` | Canvases | Baseline's value | Its error | Bounds (note 29, tab. keeps) |
|---|---|---|---|---|
| `MixedJet` | 1 to 4 | the single-borrow wagon's own even part, as in `Breakdown/OddEven/` | its own fits', PDG-scaled | $E_{\rm class}$ |
| `Template` | 5 to 8 | `Redux/`'s template column | the replicas' spread, PDG-scaled by the template's flatness | $E_{\rm azim}+E_\eta+E_{\rm class}$ |

- `Canvas_<n>_<Base>_OOAndPp` ($n=1$, 5): four columns, OO Data, pp26 Data, `<Base>` OO and `<Base>` pp26, each with its InPeak (filled) and OutOfPeak (open). The data take their system's colour (the story's: black for OO, azure for pp26), the baseline its own in both systems.
- `Canvas_<n+1>_<Base>_InPeak_OOAndPp`: InPeak alone, for slides. One column per system, both points in the system's colour: Data filled, the baseline open with dashed error bars.
- `Canvas_<n+2>_<Base>_OO`, `Canvas_<n+3>_<Base>_pp`: one system each, Data and its baseline, InPeak and OutOfPeak side by side.
- `Combined/`: as in `Gradation/`, the species' inverse-variance mean. There are no `_10Resamples` twins.

How far a null goes:

- Mix. Jet removes $E_{\rm class}$ alone, so a Mix. Jet consistent with zero says nothing of $E_\eta$ and $E_{\rm azim}$, which mixing cannot see. Only the template set speaks for the whole even fake.
- A null bounds the fake at the baseline's own precision. The Mix. Jet wagon holds the same $\Lambda$s as the data, so its error is close to the data's (and the two are nearly independent, $\rho\lesssim10^{-3}$): consistent with zero bounds the even fake at about the data's own error, not far below it.
- The template's even part also carries the share of a true ring that it absorbs (`Template/RingShare/`), so its zero bounds the fake plus that share, not the fake alone.
- In the sideband the candidates are mostly combinatorial and carry no ring (up to the signal tails the approximate windows let in), so the data's OutOfPeak value is itself a null test of the even fake on the background.

The run takes about 10 s per system, species and proxy for the replicas of the template and the closures, about 4 s for the refinement's, and about half a minute per proxy for the 36-bin file.

### `SineFitCorrection/DifferentialR/` -- the story's sine fits, bin by bin in Delta R

```
SineFitCorrection/DifferentialR/<Variable>/<Selection>/<Species>/<Proxy>/
    NoSubtraction/Canvas_1_<Var>_InPeak_OOAndPp                  OO Data, Mix. Jet OO, pp Data, Mix. Jet pp, InPeak
    NoSubtraction/Canvas_2_<Var>_OutOfPeak_OOAndPp               the same, OutOfPeak
    NoSubtraction/Canvas_3_<Var>_OO, Canvas_4_<Var>_pp           one system each: Data and Mix. Jet, InPeak and OutOfPeak
    Subtracted/Canvas_1_<Var>_DataMinusMixJet_InPeak_OOAndPp     Data - Mix. Jet, a constant fitted over Delta R
    Subtracted/Canvas_2_<Var>_DataMinusMixJet_OutOfPeak_OOAndPp  the same in the sideband: a null test
    Subtracted/Canvas_3_<Var>_InPeakMinusOutOfPeak_OOAndPp       the data's InPeak - OutOfPeak
    FitQA/<System>/<Var>BinXX/                                   the fits of bin XX, in SineFitQA/'s layout
    ResponseQA/Canvas_ResponseVs<Var>_OOAndPp                    the in-peak data's response r0, bin by bin
    ClosureQA/Canvas_IntegratedVsCombined_<System>               each series integrated, against its bins combined
```

The story's plots 3 and 4 ([`StreamlinedStory/`](#streamlinedstory----the-analysis-in-five-plots)), differential in a pair variable: a procedure of its own, at the top level of the file. `<Variable>` is an entry of `DIFFR_VARIABLES` (its folder, its symbol in titles, its cube), for now `DeltaR`, the V0-proxy distance $\Delta R=\sqrt{\Delta\eta^2+\Delta\varphi^2}$. `<Selection>` is one of `POC_SELECTIONS` (`Default/`, `AnalysisCuts/`), and `<Species>` and `<Proxy>` are the story's; `BothHyperons/` combines the two species' points by inverse variance and fits nothing (note 29, T16). OO and pp26 share every canvas but `FitQA/`, so no `<System>` level sits above them.

**Inputs.** The consumer's `FakePolDrivers/PhiAEE/<Proxy>/p3dRingObservableDeltaRVsPhiAEEVsProxyEta{InPeak,OutOfPeak}`: $\langle R\rangle$ in $(\Delta R,\varphi_{\rm AEE},\eta_{\rm Proxy})$, one cube per mass region, booked behind `doFakePolDiagnosticsQA` like the story's region map. The bare name holds every candidate and serves only the gate check below. $\Delta R$ is the distance to the proxy actually used, the borrowed jet in the mixed events. The bins of $\Delta R$ are the OO data's in-peak cube's: a cube with other bins is warned about and left out, and the axis title is read from that cube.

**Per bin.** Each region's $(\varphi_{\rm AEE},\eta_{\rm Proxy})$ map of the bin is cut into the story's slices (`PocEtaSlices` of the data's all-candidates map, every map checked against its binning), each slice is fitted with the story's sine, and $p_0$ is condensed into its even part as in plot 3: pair averages with equal weights, their inverse-variance mean over $|\eta_{\rm Proxy}|$, PDG-scaled over the bin's own pairs ($J-1$ degrees of freedom). A difference is formed slice by slice and only then paired, as in plot 4, the errors in quadrature. Each bin gives one point, at its centre: the cube keeps no mean of $\Delta R$ within a bin, so in a wide bin over a steep population the point is not where its candidates are. Several series are spread inside the bin, without $x$ error bars, and the frame ends at the upper edge of the last bin with a point.

**Why the pairing still works.** The mirror $M_z$ flips both $\eta$s, so $\Delta\eta\to-\Delta\eta$ while $\Delta\varphi$ stays, and $\Delta R$ is invariant. A pair in the slice at $+\eta_{\rm Proxy}$ and in bin $b$ mirrors into the slice at $-\eta_{\rm Proxy}$ **in the same bin**, so the pairs of one bin cancel the odd fake exactly, as the story's do, with the same proviso ([The pair symmetrization, precisely](#the-pair-symmetrization-precisely)).

**What changes bin by bin.**

- **Data and Mix. Jet no longer hold the same $\Lambda$s.** Integrated, every $\Lambda$ enters both once. Within a bin, the data's small $\Delta R$ are rich in the own jet's fragments, which sit at no particular distance from a borrowed jet, so a Mix. Jet bin holds whichever $\Lambda$s fall there by area. Quadrature is then close to exact, but Data $-$ Mix. Jet also compares two populations: it removes $E_{\rm class}$ only as far as the even fake does not depend on what differs between them. `Subtracted/Canvas_2` tests that on the background.
- **Rand. Jet is no null here, so it is left out.** Its even part vanishes because every direction's half-turn partner is drawn with the same probability ([`RandomJet/`](#randomjet----the-same-story-against-random-directions)). The partner's $\Delta\varphi$ moves by $\pi$ and its $\eta$ flips, so it lands at another $\Delta R$: the cancellation holds integrated over $\Delta R$, not bin by bin.
- **The response varies.** $r_0$ follows the amplitude of the kinematic sine ([What the sine $p_0$ measures](#what-the-sine-p_0-measures)), which follows the $\Lambda$-proxy geometry. The shape of $p_0^{\rm Even}(\Delta R)$ is the shape of the polarization only where `ResponseQA/` is flat. Nothing is corrected for it here.
- **No template column.** The template's cells resolve $\Delta R_{\rm own}/R$ only in their own coarse bins ([`TemplateCorrection/`](#templatecorrection----note-29s-template-correction)).

**What the canvases show.**

- `NoSubtraction/Canvas_1` and `Canvas_2`: one mass region each, named in the title. Each system keeps its colour; the data are filled with solid error bars, Mix. Jet open with dashed ones. Where the two meet, a bin has nothing to subtract.
- `NoSubtraction/Canvas_3` and `Canvas_4`: one system each, in the story's looks, InPeak filled and OutOfPeak open. Mix. Jet is dashed and everything else solid, since pp's own dashes would read as Mix. Jet here.
- `Subtracted/`: OO and pp26 on each canvas, a constant fitted to each over $\Delta R$ with the points' PDG-scaled errors. Its $\chi^2/{\rm ndf}$ is the test of any $\Delta R$ dependence, and its value the series' inverse-variance mean. `Canvas_2` should vanish in every bin (up to the signal tails the approximate windows let in), and `Canvas_3` needs no control at all.
- `FitQA/<System>/<Var>BinXX/`: `DrawPocSliceFits` of the samples the bin holds, the in-peak data first (the reference of every $\Delta p_0$), laid out as the story's `SineFitQA/<System>/`: the pair averages in the folder, the odd parts in `SymmetrizationQA/`, every slice in `NonSymmetrizedQA/`. `PerSlice/` follows `gPocPerBinNominalOnly` (nominal: `Default/` and `LeadJet`). A bin without in-peak data is counted. There is no `FreeFrequencyQA/`, `P0VsP1/` or `_10Resamples` twin per bin.
- `ResponseQA/`: each slice's $r_0=\tfrac{\alpha^2}{3}\overline{{\rm Var}_b(R)}$ (`Note27SliceOf`), condensed with the even part's own weights (the $p_0$ errors, through the same pairing and mean), so it is what a ring of unit amplitude adds to that point, at first order. No error bars, as in `Note27Checks/Response/`. `BothHyperons/` combines it with the $p_0$ weights, so it stays the response of the combined point.
- `ClosureQA/`: seven columns per system, the four samples and the three differences, each with two values. The square is the integrated value, from the story's own region maps (`p3dRingObservableVsPhiAEEVsProxyEtaVsMassRegion`, sliced, fitted and condensed here as the story does: plot 3's and plot 4's numbers). The diamond is the inverse-variance mean of the series' points, PDG-scaled (`Subtracted/`'s constants). The two hold the same candidates and should agree, except Data $-$ Mix. Jet, whose bins hold different $\Lambda$s in its two terms.

**The gate check.** Each region's cube, summed over every $\Delta R$ bin (flows included), must hold the story's region map's candidates, cell by cell; the bare cube must hold those of `p2dRingObservableVsPhiAEEVsProxyEta`. A mismatch is warned about once, with the number of cells and the two totals, and counted afterwards. It fires when a cube's mass gate is not the region map's (InPeak `v0InMassPeak`, OutOfPeak the sidebands of `v0InMassWindow`), or when candidates fall in the overflow of $\Delta R$, which this check counts and no plotted bin does.

**A ROOT limitation.** `TProfile3D::Project3DProfile` first builds a `TH3D` of the cube's binning (`ProjectionXYZ`), which refuses a cube mixing variable and fixed axes and returns a null pointer, then dereferenced (ROOT 6.36): the $\Delta R$ axis is variable, $\varphi_{\rm AEE}$ and $\eta_{\rm Proxy}$ fixed. `DiffRVariableAxes` therefore rewrites each fixed axis of the cube as the explicit list of its own edges before projecting (`TAxis::Set`; the bins, and so the contents, are untouched). The rewritten edges are bit-identical to the fixed ones for the consumer's 32 bins over $[-\pi,\pi]$ and 40 over $[-1,1]$, which matters, since `PocSameMapBinning` compares the story's maps exactly.

### Output layout

Per family ($\Lambda$, $\bar\Lambda$, both), in this order:

| Folder | What | Sweeps variations? |
|---|---|---|
| `EtaProxy/`, `EtaSplitStudies/`, `EtaV0/` | the main $\eta$ dependences | yes |
| `AEE/` | $\langle R\rangle$ vs $\phi_\Lambda - \phi_p^*$, one folder per proxy (`Ring<Proxy>AEE/`), plus `Mass_Selection/` | yes / **no** |
| `AEE_SignalExtracted/<Proxy>/` | the same axis after signal extraction (see [below](#reading-the-aee-signal-extraction)) | yes |
| `HEE/` | $\langle R\rangle_{\rm LeadJet}$ vs $\cos\theta_{\rm HEE}$, by mass region and split by the sign of the AEE angle, plus `CrossSystem/` | **no** / yes |
| `CheapSigExtract/<proxy>/` | integrated $\langle R\rangle$ in and out of the mass peak, and their difference | yes |
| `IntegratedSummary/<proxy>/` | the integrated value per proxy, all variations on one axis | yes |
| `SignalExtraction/<proxy>/` | $\langle R\rangle_{\rm meas}$, $\langle R\rangle_S$, $\langle R\rangle_B$ side by side and across systematics | yes |
| `ProxyPt/`, `PVz/`, `QA_Mult/`, `OtherAngDepndncs/`, `BruteForce/` | the rest | yes |

Outside any family, at the top level: `RingVsLongitudinal/`, `RingVsLongitudinal_CheapSigExtract/`,
`Corrections/`, `PerV0Subtraction/`, `CompetingMassQA/`, `TemplateCorrection/` and
`SineFitCorrection/` (see [their sections](#perv0subtraction----the-paired-subtraction-and-the-error-it-saves)),
`CrossFamily_Integrated/` (with `SigExtracted/` inside) and `ProofOfConcept/` (see
[its section](#proofofconcept----the-mass-peak-against-three-controls)).

Every family reads its own files, which carry one species, so the species of every canvas is the
family's: `Lambda/HEE/Canvas_HEE` is the $\Lambda$ one, `BothHyperons/HEE/Canvas_HEE` the all-V0s
one. No output name carries a species.

> **TODO.** The mass-region canvases (`HEE/` and the `Mass_Selection/` canvases under `AEE/`) still
> read only `ConsumerResults_<dataSuffix>.root` and draw Data alone; only the in-peak HEE curve has a
> `CrossSystem/`. Both are differential rather than categorical, so they want the variations overlaid
> through `DrawComparisonCanvas` rather than the integrated drawer. (Actually not a big "TODO": these
> are postponed because their plots would be really messy and wouldn't really contribute to the
> bigger picture right now)

Blocks that need a specific position in the file **must run from inside the observable loop**:
directory order in a ROOT file is *creation* order, so a block written after the loop lands after
every group regardless of where its table entry sits. `runEtaSplitStudies()` and `runAeeHeeBlocks()`
are hooked that way.

### Naming

Consumer object names encode their ROOT type and a long "what is this" prefix, which produced folders
like `Lambda/EtaProxy/pRingObservableProxyEta` -- most of it repeated from the group folder above.
`DeriveObservableName` strips mechanically:

1. drop the type marker, `p2d` or `p`;
2. drop a leading `RingObservable`, **only** if something remains and it does not start with `Vs`.

That guard is what keeps `pRingVsCentrality` readable as `RingVsCentrality` instead of the meaningless
`VsCentrality`. Where the derived name is still unwieldy -- the AEE observables -- a `displayName`
field on `ProfileConfig` or `CategoricalObservable` overrides it.

Every proxy folder holds the same object names, so a name derived from the object alone would send the
three proxies into one output folder, as new cycles of the same canvases: no error, and the browser
shows only the last. `WithProxy` therefore puts the proxy into every name. A `Proxy` token becomes the
proxy (`ProxyEta` --> `LeadPEta`, `RingVsProxyPt` --> `RingVsLeadPPt`); a name without one gets the
proxy as a prefix (`PVz` --> `LeadJetPVz`, `EtaLambda` --> `SubJetEtaLambda`, `RingEtaCuts` -->
`LeadPRingEtaCuts`), unless it already names it (`RingLeadJetAEE`). The BruteForce axis uses the same
names, so its labels carry the proxy as well.

> **Fix a bad name with an override, not by extending the rule.** The rule is meant to stay small
> enough to hold in your head; a pile of special cases in it is worse than three explicit strings in
> the table, where the judgement is visible and reviewable.

**Titles are read, not written.** The x and y titles come from the data profile, i.e. from the
consumer's own booking, so they cannot drift from it. The proxy is added as a subscript of the y title
(`<#it{R}>` --> `<#it{R}>_{LeadP}`), since several x titles (`EtaV0`, `PVz`) do not name it. The one
addition is `xTitleSuffix`, for the eta-sign splits of the proxy $p_{\rm T}$, whose selection the
consumer states only in the histogram title.

Any new field on those structs goes at the **end**, since the tables use positional aggregate
initialisation.

### Which variations appear where

Three flags on `VariationConfig` decide membership, so adding a variation to a canvas is a one-line
table edit: `inRedux`, `inPtGateStudy`, `inEtaGateStudy`.

The full systematics canvas had become unreadable -- nine curves plus data, several of them
gated/ungated pairs whose interest is a comparison against a specific *partner* rather than against
the data. Those move to focused canvases and drop off the reduced one. Data-like is also off it: it
is the crudest of the mixing proxies, cheaper even than prevJet, and does not carry the correlations
between the angular distributions in full.

The two gate studies have **opposite polarity**, which is the thing most likely to be misread later.
The $p_{\rm T}$ study asks whether *adding* a gate changes an artificial proxy. The $\eta$ study asks
what is lost by *removing* one, since $\eta$ gating is now the default -- an invented direction that
ignores the experimental acceptance produces an observable the data could never have produced. So the
pair is (gated parent, ungated variation), and `Data - Var` reads as the cost of not gating. Only
RandJet and PerpToJet exist in both forms; the data-like proxy gates on $\eta$ by construction.

> **Every canvas drawn from the full variation set must emit its redux twin from the same call site.**
> Emitting them apart is how two loops end up disagreeing about which variations they show -- exactly
> the drift that once let an all-V0s canvas into the $\Lambda$ folder. `ReduxSubset()` is the single
> definition of the reduced set.

### Integrated values: read them, do not recompute them

The consumer already publishes the integrated $\langle R\rangle$ in **bin 1** of the `TProfile1D`
`IntegratedCuts/<Proxy>/pRingCuts`, one per proxy. The Toy Model publishes
its own in `WithEtaGate/BothCuts/All/pRingProxyJet`, a single-bin `TProfile`. Those are authoritative
and are read directly.

> Note `pRingProxyJet`, **not** `pRingProxy`: the latter uses $\hat z$ as the axis rather than a jet
> direction, and is a different observable entirely.

This macro used to re-integrate each differential profile with `GetIntegratedProfile`, once per
observable folder, which recomputed a number that already existed by a different route -- a recipe
for two values quietly disagreeing after an innocent rebin. Those per-observable folders have been
removed in favour of one `IntegratedSummary/` per family.

The two routes can legitimately differ in one way: re-integrating covers only the histogram's bins,
so anything in the **underflow or overflow is silently excluded**, while the consumer's value counts
every candidate. Angular axes are safe by construction -- they cover the full interval -- but the
proxy-$p_{\rm T}$ and `EtaV0` axes do overflow, confirmed, with a small shift in some fake-ring
estimators (RandJet without the $\eta$ gate among them). A small unexplained difference on the
centrality axis was also observed. In all of these the consumer's value is the one to report.

`GetIntegratedProfile` survives only for the brute-force and cross-family canvases, which put the
*observable* on the axis rather than the variation. Both place each value by its **own** variation,
never by position: a variation absent for one observable or one family leaves a gap (or, on
BruteForce, drops that variation's series), instead of shifting the values after it under the wrong
labels.

> **TODO (needs the consumer's code in hand):** confirm every reported observable's integral is
> available from one of the `IntegratedCuts` X bins, so that no observable needs a per-observable
> integral at all.

### Reading the signal-extraction results

`sigExtractDir` is the sixth argument, defaulting to `<consumerDir>/../results_SigExtract`; pass
`"none"` to skip those plots entirely. Two things every fetch must respect:

- **Check `hExtractionStatus` bin 1 first.** A failed extraction writes no value histogram, but a
  zero-filled one would be indistinguishable from a real measurement of zero.
- **Never re-derive a stored difference.** `hRSigMinusRBkg`, `hIntegratedDiff*` and `hAEE_*` are
  computed where the primitives and their covariance are in scope. Differences between *systematic
  variations* are a different matter -- those come from independent consumer runs, so quadrature there
  is correct, and that is what the systematics canvases do.

$\langle R\rangle_{\rm measured}$ is **not** the same number as the "Data" column: the summary
framework averages over the consumer profile's whole mass range, while $\langle R\rangle_{\rm meas}$
is restricted to the achieved peak window. That is why it deliberately gets no systematics canvas of
its own -- two views of the same candidates through different code paths should not be read as
independent measurements.

### Reading the AEE signal extraction

`AEE_SignalExtracted/<Proxy>/` carries the extraction against $\phi_\Lambda - \phi_p^*$, one folder per
proxy, read from the folders `signalExtractionRing` writes per proxy
(`HelicityEfficiencyQA_PhiLambdaPhiProtonStar[_EtaBinned]/.../<Proxy>/`). Each of the three eta
splits (`NoEtaSplit`, `EtaProxyPos`, `EtaProxyNeg`) rides in the canvas **name**, so the three
variants list side by side:

| Folder | What |
|---|---|
| `AEEangle/` | per bin: `Canvas_Decomposition_PeakWindow_<split>`, `Canvas_Decomposition_FullMass_<split>` (against the consumer's full-mass curve), `Canvas_SigMinusBkg_<split>` |
| `AEEangle/CrossSystem_Angular/` | each quantity across a few wagons (data vs mixed events, analysis cuts) |
| `Combined/` | the angle-combined digests, `Canvas_Combined_<split>`, with their QA in `QA/` |
| `Combined/CrossSystem_Categorical/` | the combined $\langle R\rangle_S$, $\langle R\rangle_B$ and their difference across every variation |
| `EtaComparison/`, `ANCuts/` | the combined results by proxy $\eta$ sign, unsplit against recombined |
| `EtaBinned/` | the $\eta_{\rm Proxy}$-binned extraction: maps, every slice against the angle, the $\eta$ dependence, the recombination and its closure |

These objects live at the **top level** of the extraction file, outside its `Ring/` folder, because
their consumer source (`FakePolDrivers/PhiAEE/`) sits outside `Ring/` too. A path built the way the
per-proxy `IntegratedSummary` ones are built finds nothing.

`CrossSystem_Categorical/` reads rows 3, 4 and 5 of `hCombinedSummary`, so it is **coupled to the row
order** of that histogram in `signalExtractionRing.cxx`. Changing the order there without changing it
here produces plausible-looking plots of the wrong quantity.

`Canvas_SigMinusBkg_<split>` is read from `hRSigMinusRBkg`, never recomputed: $\langle R\rangle_S$
and $\langle R\rangle_B$ share the sideband primitives, and quadrature understates their difference
by roughly a fifth.

### The cheap cross-checks

`CheapSigExtract/<proxy>/` and the `Mass_Selection/` canvases answer "how far does the background
pull the number?" without fitting anything. The former reads
`IntegratedCuts/<Proxy>/p2dRingCutsV0MassPeak` at X bin 1 ("All Lambda") crossed with the mass flag, where
**Y bin 1 is strictly out of the mass peak and Y bin 2 strictly in it** -- bin numbers, not fill
values, since the consumer fills 0 and 1 on a `{2, 0, 2}` axis. It produces the two states as
separate redux-style axes, plus `Canvas_InVsOutOfMassPeak` and `Canvas_InMinusOutOfMassPeak`.

> **That difference IS plain quadrature**, unlike the differences inside the signal extraction. In-
> and out-of-peak candidates occupy disjoint mass regions, so the two measurements share no
> candidate and are independent. The two kinds of difference now sit close together in the output,
> so the distinction is worth carrying: quadrature is correct between independent *samples* and
> wrong between correlated *functions of the same primitives*. They are **deliberately independent** of `signalExtractionRing`,
so that a disagreement between the two is informative rather than circular.

Inside an AEE observable's `Mass_Selection/`, two canvases with different jobs:

- `Canvas_MassSelection` -- in-peak against out-of-peak, built from the `massVariations` files
  (`_excludeOutOfPeak` / `_excludeInPeak`), and carrying a third curve, the unselected data.
- `Canvas_SidebandAgreement` -- left sideband against right, which the `massVariations` route cannot
  produce since it only knows in and out. **Read this one first**: a sideband subtraction is only
  meaningful if the two sides agree, so this is a precondition for trusting anything above it.

The two also read *different inputs* -- separate mass-cut consumer files versus slices of the
mass-region axis in one nominal file. They should agree, and a disagreement is worth knowing about.
All mass-region canvases draw their colours from one set of constants so the legend need not be
re-learned between them.

**The mass-region axis.** The consumer's `axisMassRegions` has exactly five bins: left sideband, left
gap, peak, right gap, right sideband, built from `PeakWindowNSigma`, `SidebandInnerNSigma` and
`SidebandOuterNSigma`. Masses outside the sidebands go to the under/overflow. Only the sidebands
(bins 1 and 5) and the peak (bin 3) are drawn, from one table, `kMassRegions`. An axis with any other
number of bins is refused with a warning, never sliced by guesswork. (TODO: the gap bins, 2 and 4:
draw them, or not?)

### Presentation

Curves are drawn as zero-x-width point graphs with a small per-curve horizontal offset, not as
superposed histograms. ROOT's default `ErrorX` gives every `"PE"` histogram a horizontal bar half a
bin wide, which carries no information the axis does not already show, and eight curves put eight
sets of them inside every bin with all markers at identical $x$. The offset index is **shared between
the upper and lower pads**, so a curve sits at the same $x$ in both and can be followed down.

Categorical points are placed by index within their axis, so a filtered subset must be **rebuilt**
rather than have entries dropped -- dropping would leave gaps where the removed columns used to be.

Every object read is species-agnostic, so every family draws the same set of canvases, and the
species is the family's. In `BothHyperons` that set is the mixed $\Lambda$-like one, which is the QA
for species competition: with balanced yields its AEE dependence should cancel, so a residual measures
the imbalance rather than a physics asymmetry.

### The skip summary

Nothing is skipped silently, and nothing floods the log. Every skip is counted per (reason, object),
together with the distinct files or canvases it happened in, and the log **ends with a skip summary**,
one line per (reason, object):

```
 Skip summary (one line per reason and object, over the whole run)
  object absent (optional): FakePolDrivers/PhiAEE/LeadP/pRingObservableVsPhiAEE -- 27 times, in 27 files
  curve with no usable bin: Data-like Jet -- 31 times, in 31 places
```

Two kinds of skip, two treatments:

- **Absences** -- a configuration that was not run, an object behind a consumer switch that was off --
  are only counted. One switch can take the same object out of every file, and a warning per read
  would bury everything else.
- **Anomalies** -- a refused mass axis, mismatched binnings, an empty sample, a failed fit, an
  extraction flagged invalid -- and objects every file should hold are also **printed the first time
  they are met**, so they show up in context. Their repeats are only counted.

What is not a skip is not logged: a reference not requested and a disabled signal extraction (stated
once in the run banner), an observable with no toy counterpart, the full-ring-only filters, a variant
canvas that would only repeat another, and empty bins inside a curve, which show as gaps.

### Reference paths

`MC_REF_DIR`, `PP_REF_DIR`, `PP_SUBSAMPLE_DIR`, `OO_REF_DIR` and `TOY_MODEL_PATH` are **hardcoded at the top of
`run_all_wagons.sh`**, not discovered. Update them there if the local storage layout changes. Set any of them to `""` to drop that overlay.

---

## `zvtxBitForensics.cxx`

**Step 7**, once per wagon, run in parallel across `FORENSICS_JOBS` workers. Output: `results_consumer/zvtxBitForensics.root`.

Bit-level and integrity QA on the **raw derived AO2Ds**, before any O2 abstraction. It validates the inputs the event-mixing machinery depends on -- storage truncation, repeated stored values, duplicated collision rows, index-column integrity and mixing-bin occupancy -- reading raw ROOT with
no O2 headers, so its verdict is independent of the code it is validating.

It needs the O2Physics environment (`alienv enter O2Physics/latest`), because it uses `hadd` to merge its parallel batch outputs.

It is a genuinely different kind of tool from the rest -- a diagnostic rather than a measurement, with its own statistical model and a two-mode worker/finalize structure -- and is documented at length in the [appendix](#appendix----ao2d-bit-forensics-in-detail) below.

---

# Appendix -- AO2D bit forensics in detail

**File:** `zvtxBitForensics.cxx` -- **Step 7** of `run_all_wagons.sh`, once per wagon.

## 1. Why this exists

The consumer task uses `SameKindPair` event mixing to build a baseline in which the jet proxy of one collision is borrowed by another. That baseline is only meaningful if the borrowed proxy is genuinely uncorrelated with the target collision. Two failure modes would quietly break it:

1. **Self-correlation through indexing** -- a collision borrowing from itself, or an off-by-one in the relational index columns, so that jets/V0s are associated with the wrong collision.
2. **Self-correlation through duplicated rows** -- the same physical collision written twice into one dataframe under two different `globalIndex` values. The consumer's self-index guard cannot see this: the indices genuinely differ, the delta-index histogram reports a healthy separation, and the borrowed proxy is nonetheless from the same event.

Both are invisible from inside the task. This tool checks them from raw ROOT, with no O2 headers and no framework assumptions, so its verdict is independent of the code it is validating.

The investigation started from a different observation: **bit-identical `fZvtx` values appear in the AO2Ds**, and also bit-identical `fJetPt`. The primary vertex z is a fit output over many trajectories and has no detector-level discretisation, so the naive expectation is that exact repeats should essentially never occur. **That expectation is wrong, for two compounding reasons.**

## 2. Why bit-identical values are expected (i.e, have you heard of the "Birthday Paradox"?)

### 2.1 The stored grid is far coarser than float32

Between the vertex fit and the derived table sits the AO2D writer, which applies deliberate lossy compression: `truncateFloatFraction(value, mask)` performs a bitwise AND on the IEEE-754 word, zeroing the low mantissa bits. Different columns get different masks.

> **Unverified constant.** The collision position is probably using the `0xFFFFFFF0` mask (4 low bits cleared, 19 mantissa bits kept) and track `1/pt` something far more aggressive such as
> `0xFFFFFC00` (10 cleared, 13 kept). These specific hex values have **not** been confirmed against the O2 source yet, but you can find similar masking for them under "AliceO2/Detectors/AOD/src/AODMcProducerHelpers.cxx", "AliceO2/Common/MathUtils/include/MathUtils/detail/TypeTruncation.h" and "AliceO2/Detectors/PHOS/workflow/src/StandaloneAODProducerSpec.cxx". 

I myself couldn't really find much more info on those, so me and Claude just built a tool that measures the surviving bit count empirically and does not rely on them (thanks, Claudinho!).

With 19 surviving mantissa bits the relative step would be `2^-19 ~ 1.9e-6`, so when around `|z| = 5 cm` the absolute grid step is roughly `7.6e-6 cm`. That is a real, finite grid: about `10^6` usable cells across a +-10 cm acceptance, rather than the `~10^9` untruncated float32 would provide.

### 2.2 The birthday paradox is stronger than intuition suggests

The relevant quantity is not the probability that a *given* pair collides, but the number of pairs, which grows as `N^2`. For a smooth density `p(z)` sampled on a grid of local step `q(z)` (which is essentially the case of the FT0M centrality distributions, so this applies directly to them):

```
E[colliding pairs] = C(N,2) * INTEGRAL p(z)^2 q(z) dz
                   ~ ((N-1)/2) * SUM_i p(z_i) q(z_i)
```

For a Gaussian of `sigma ~ 5 cm` (`p ~ 0.08 cm^-1` at the peak) and `q ~ 7.6e-6 cm`, the per-pair collision probability is `~6e-7`. With `N = 1e5` collisions that is `~5e9` pairs and therefore
**~3000 expected duplicate pairs**; at `N = 1e6` it is `~3e5`.

**Seeing many repeated `fZvtx` values is the _null_ hypothesis, not the anomaly!** The formula above is what turns "this looks weird" into a quantitative test, and it is exactly what the `Counters/` directory implements.

### 2.3 What this does *not* test

Repeated `fZvtx` values are nearly orthogonal to mixing safety. Mixing bins on `axisPVz`, whose bin width is `1/3 cm`; two collisions agreeing to the last bit land in the same bin as two collisions differing by `1e-6 cm`. Bit-identity carries no extra information about whether mixing is correct. The checks that *do* bear on mixing are the `Fingerprints/`, `Integrity/` and `MixingPool/` modules.

In other words, this is just a measurement of how much the birthday paradox can affect us, not a QA of the actual event mixing engine by ALICE in O2Physics code (which we obviously assume is correct, up to an error on my dev hands, not the O2Group's dev team!).

## 3. Running it

Automatically, as Step 7 of the coordinator, is probably the most guaranteed form:

```bash
./run_all_wagons.sh                    # includes forensics
./run_all_wagons.sh --skip-forensics   # skips Step 7
```

Manually, in worker + finalize form (I myself never ran it like this, but this be working as is described below!):

```bash
# One manifest per batch: one absolute AO2D path per line.
ls -d $PWD/AO2Ds/AO2D*.root > batch_0.txt
zvtxBitForensics.exe batch_0.txt zvtxForensics_batch_0.root
# ... repeat per batch, in parallel ...
hadd -f zvtxBitForensics.root zvtxForensics_batch_*.root
zvtxBitForensics.exe --finalize zvtxBitForensics.root
```

Output lands in `results_consumer/zvtxBitForensics.root`, logs in `results_consumer/logs/zvtxBitForensics.log`, matching the `auxiliarySummaryPlots` convention. The manifests for each batch and the partial `.root` files live in a temporary `results_consumer/.forensics_batches_<PID>/` folder that is removed on completion **and** on interrupt.

> **This requires `hadd`**, i.e. the O2Physics environment (`alienv enter O2Physics/latest`).

### 3.1 Parallelism

`FORENSICS_JOBS` in `run_all_wagons.sh` defaults to **24**. Only a handful of branches are read per file (`SetBranchStatus("*", 0)`), so per-file cost is basket decompression rather than streaming whole AO2Ds. 24 saturates a SATA SSD and leaves headroom on NVMe. Raising it further only helps if the step proves CPU-bound rather than I/O-bound. Files are distributed **round-robin**, not in contiguous chunks, so that variation in AO2D size does not load a single worker.

### 3.2 Why two modes, and why `--finalize` is mandatory

**A ratio is not additive under `hadd`.** Merging two files each holding `obs/exp` would sum the ratios, which is meaningless. Every ratio in this tool is therefore stored by the workers as a separate `(numerator, denominator)` pair; `hadd` sums each independently; `--finalize` reopens the merged file and performs the division, writing the result back in-place.

The birthday expectation is quadratic in `N` **within a dataframe**, so it is computed per-DF and accumulated. Since each worker owns whole files (hence whole dataframes), summing per-DF contributions across workers is exactly correct.

> **If you add a histogram to this tool, it must be additive.** Never write a ratio, mean, or
> fraction from a worker. Write its numerator and denominator, and divide in `runFinalize()`.

### 3.3 Why not `TChain`

Chaining `DF_x/O2ringcollision` with `DF_y/O2ringcollision` erases the dataframe boundary -- and the dataframe boundary *is* the scope of event mixing, since `SameKindPair` never crosses it. A duplicate pair spanning two dataframes is harmless; the identical pair inside one dataframe is the one that can contaminate the baseline. Chaining would merge those two populations and report a number answering neither question. The tool iterates `DF_*` directories explicitly and treats each as its own unit; parallelism comes from distributing whole *files*, which is the natural I/O shard.

## 4. Output structure

### `Truncation/`

| Histogram | What it measures | How to read it |
|---|---|---|
| `hTrailingZeros_<col>` | Distribution of trailing zero mantissa bits | The **lowest populated bin** is the truncation depth: that many low bits were cleared by the writer. `23 - that` is the surviving precision. |
| `hTrailingZerosVsBinade_<col>` | Truncation depth vs `floor(log2\|value\|)` | A **horizontal band** means relative (mantissa-mask) truncation: constant significant bits, absolute step scaling with magnitude -- so a single "precision in cm" number would be misleading. A band **sloping with the binade** means fixed absolute rounding. |

### `Duplicates/`

| Histogram | What it measures | How to read it |
|---|---|---|
| `hMultiplicity_<col>` | How many rows share each distinct stored value | Long tail is expected wherever the density is high. You can compare its integral against `Counters/` rather than eyeballing it. |
| `hLogSpacing_<col>` | `log10` of the gap between adjacent distinct values | Spans many decades because sparse tails leave many empty grid cells between populated ones. Mostly superseded by the next row. |
| `hSpacingOverGridStep_<col>` | Gap divided by the **local** grid step | The strong evidence. Dividing out the magnitude dependence makes a true quantisation grid appear as a **picket fence of peaks at 1, 2, 3, ...**. If that fence is there, the grid is confirmed. A smooth continuum with nothing at small integers falsifies the grid hypothesis. |
| `hDuplicateRowGap_<col>` | `log10` of the row separation between **consecutive** value-sharing entries, in table order | Broad and featureless for chance coincidences. A **spike at small gaps** points at split vertices or double-written rows. See [section 6.1](#61-why-row-gaps-are-consecutive-rather-than-all-pairs) for why this is not an all-pairs enumeration. |
| `pMultiplicityVsValue_<col>` | Mean multiplicity vs value | Should track `p(z) * q(z)`: highest where the distribution is dense. |

### `Counters/` (additive; ratios appear after `--finalize`)

| Histogram | Meaning |
|---|---|
| `hEntriesPerColumn`, `hDistinctPerColumn` | Rows read and distinct values, per column |
| `hObservedDuplicatePairs`, `hExpectedDuplicatePairs` | Observed vs birthday-model pair counts, per column |
| `hNonFinitePerColumn` | NaN/inf guard. **Should be empty.** |
| `hConstantColumnDataframes` | Dataframes in which a column took a single value -- such a column contributes nothing to the fingerprint test |
| `hObservedPairsVsDfSize`, `hExpectedPairsVsDfSize` | The same counters for `Zvtx`, binned in `log10(collisions per dataframe)` |
| `hDuplicatePairRatio` *(finalize)* | **The headline number.** Ratio near 1 = pure numerical coincidence, expected and harmless. Large excess = suspect duplicated rows. Large deficit = the density model or the measured truncation is wrong. |
| `hDistinctFraction` *(finalize)* | Fraction of rows carrying a distinct value, per column |
| `hDuplicatePairRatioVsDfSize` *(finalize)* | **Should be flat at 1** across dataframe sizes. This is a nontrivial confirmation: observed and expected each vary by orders of magnitude across the range while their ratio does not. A **slope** means the quadratic birthday law is wrong and something other than chance generates the repeats. |

### `Fingerprints/`

A "fingerprint" is the concatenated bit patterns of the stored collision columns, in the order
`Zvtx, CentFT0M, CentFT0C, CentFV0A, InteractionRate`. The test is **cumulative**: bin `k` counts
collision pairs agreeing bit-for-bit on the *first k* columns.

| Histogram | How to read it |
|---|---|
| `hObservedFingerprintPairs` | **Read the shape, not the value.** Chance coincidences fall steeply with each added column. A genuinely duplicated row matches on *everything*, so real duplicates make the curve **plateau at a nonzero floor**. Steady falloff = healthy. Plateau = duplicated collision rows. |
| `hExpectedFingerprintPairs` | Chance expectation assuming column independence. The three centrality columns are all multiplicity-derived and therefore **mutually correlated**, so this product is a **lower bound** on the true chance rate, never an upper bound. Treat it as a reference curve, not a threshold. |
| `hFingerprintGroupSize` | Size of each full-fingerprint group. **Should be empty** on healthy data. |
| `hFingerprintRowGap` | Row separation between consecutive members of a full-fingerprint group, linear from 0. A spike at `\|dRow\| = 1` is consecutive duplicated rows -- the signature of a split vertex or a double write. |

The cumulative construction is what removes the need for an independence model: the plateau-versus-
falloff reading is assumption-free, which matters precisely because the centrality columns are
correlated in an uncontrolled way.

**Scope:** computed **per dataframe only**. Cross-dataframe repeats cannot reach the mixing pool,
and restricting to per-DF also removes the problem of merging a global hash map across workers.

### `Integrity/`

| Histogram | How to read it |
|---|---|
| `hIntegrityViolations` | Labelled counter. **Every bin should be zero.** Bins: index `< 0`; index `>= nCollisions`; index not sorted; more than one leadP row per collision; missing collision tree; missing indexed tree; non-finite value. |
| `hIndexRangeExcess` | Signed distance outside `[0, nCollisions)` per table (`0=jet, 1=leadP, 2=V0`). A stripe at `+1` or `-1` is the **off-by-one**, localised to a specific table. |
| `hRowsPerCollisionLeadP` | The producer writes **at most one** leading-particle row per collision, and the consumer's `getMixLeadPPt` relies on that by taking `rows.begin()`. Nothing in the data model enforces it. **Bin 2 and above must be empty.** |
| `hRowsPerCollisionJet`, `hRowsPerCollisionV0` | Characterisation of table occupancy |
| `hCollisionContentPattern` | Which tables reference each collision (`jet` / `leadP` / `V0` bitmask) |

> **The "empty" bin of `hCollisionContentPattern` will be populated on healthy data.** The producer
> writes the collision row *before* the jet and leading-particle logic, which has early returns
> (`fjParticles.size() < 1`, `jets.empty()`) and a `minLeadParticlePt` gate. Orphan collisions
> therefore exist by construction. This is characterisation, not an alarm.

### `MixingPool/`

Bins collisions on the mixing grid `(Zvtx, proxy pT, centrality)` using the consumer's own axes, and reports what each collision could possibly mix with. (this needs to be updated if you really want "consumer Vs this script" matching, if the axes are ever updated)

| Histogram | How to read it |
|---|---|
| `hCollisionsPerDataframe` | Whether dataframes are large enough for mixing at all |
| `hMixBinOccupancyLeadP`, `hMixBinOccupancyLeadJet` | Collisions per mixing bin, per dataframe |
| `hMixPoolOutcomeLeadP`, `hMixPoolOutcomeLeadJet` | Three-way per-collision verdict: *no proxy*; *proxy, alone in bin*; *proxy, partner available*. **The middle bin is the useful number**: those collisions can never be mixed regardless of `mixedEventWindowSize`, so it is an upper bound on mixing efficiency computed without running the consumer. |
| `hZvtxAcceptance` | Collisions surviving the `\|Zvtx\| < 10 cm` filter |

## 5. Reading a run: checklist

1. `Counters/hDuplicatePairRatio` near 1 for every column -> repeats are chance, as predicted.
2. `Counters/hDuplicatePairRatioVsDfSize` flat -> the birthday model itself is validated.
3. `Fingerprints/hObservedFingerprintPairs` falling steeply with no plateau -> no duplicated rows.
4. `Integrity/hIntegrityViolations` entirely empty -> indices and the one-leadP-per-collision
   invariant both hold.
5. `Duplicates/hSpacingOverGridStep_Zvtx` showing the integer picket fence -> the storage grid is
   confirmed and the measured truncation depth is trustworthy.
6. `MixingPool/hMixPoolOutcome*` -> how much of the sample is mixable at all.

If 1-4 all pass, the AO2Ds are clean and any residual mixing problem lives in the consumer, not in
its input.

### 5.1 Progress and logging

Each worker writes a timestamped progress log to
`results_consumer/logs/forensics_logs/batch_<N>.log`, flushed line by line so the
file is always current and `tail -f` works during a run:

```
[0:00:00] Worker started.
[0:00:00]   files    : 12
[0:00:00] [1/12] AO2D_7.root
[0:00:00]     DF 1/8 DF_2300474821381920 ...
[0:00:09]     DF 1 done: 9812 coll, 41233 jets, 8901 leadP, 22104 V0 | read 0.31s cols 7.94s fprint 0.28s integ 0.44s proxy 0.19s pool 0.03s | total 9.19s
[0:01:14] [1/12] done in 74.2s (78411 collisions) | elapsed 0:01:14 | ETA 0:13:36
```

The `DF n/m ...` line is printed **before** that dataframe is processed, so if a
worker hangs, the last line of its log names what it hung on. The per-stage
timings double as a profiler: `cols` covers the truncation and duplicate
analysis, `fprint` the fingerprint scan, `integ` the index validation, `proxy`
the jet and leading-particle columns, `pool` the mixing-bin occupancy.

Per-file lines carry a running ETA extrapolated from the mean time per file so
far. AO2D sizes vary, so treat it as an order of magnitude rather than a
deadline.

## 6. Design constraints worth preserving

### 6.1 Why row gaps are consecutive rather than all-pairs

The row-separation histograms record the gap between **consecutive** members of
a value-sharing group after sorting that group by row, not the gap of every
pair inside it. There are two independent reasons, and both matter.

**Cost.** All-pairs enumeration is `O(m^2)` in the group size. `fInteractionRate`
is a timeframe-level quantity and is effectively constant within a dataframe, so
it forms a single group containing every collision. At 10k collisions per
dataframe that is `5e7` pairs, each with a `log10` and a histogram fill, for one
column in one dataframe. Measured against the consecutive-gap alternative:

| group size | all pairs | consecutive gaps | speedup |
| --- | --- | --- | --- |
| 1 000 | 3.7 ms | 0.018 ms | ~200x |
| 5 000 | 86 ms | 0.086 ms | ~1000x |
| 10 000 | 339 ms | 0.184 ms | ~1800x |

(Benchmarked with a plain array increment in place of `TH1D::Fill`, so the
all-pairs column is a lower bound on its real cost.)

**Statistics.** The question the histogram asks is whether value-sharing entries
sit *adjacent* in the table. Consecutive gaps answer that directly. All-pairs is
dominated by the trivial combinatorics of large groups -- a group of `m` entries
contributes `m(m-1)/2` mostly-large separations -- which buries the small-gap
signal the plot exists to expose. The linear version is therefore the sharper
statistic as well as the affordable one.

> **This changed the contents of `hDuplicateRowGap_*` and `hFingerprintRowGap`.**
> Their normalisation and shape are not comparable with output produced before
> this change.

### 6.2 Other invariants

- **Additivity.** Workers write only summable quantities. Ratios exist only after `--finalize`.
- **Fixed axes.** Every histogram axis is fixed at book time. Auto-ranging (`TH1(name, title, n,
  0.0, 0.0)`) would give each worker a different axis and make `hadd` unmergeable *silently* --
  hence the explicit `axisLow`/`axisHigh` fields in `ColumnSpec`.
- **Per-dataframe scope.** Duplicate and fingerprint statistics are computed within a dataframe,
  matching the scope of `SameKindPair`.
- **No error bars on ratios.** `writeRatio()` deliberately sets zero errors: numerator and
  denominator are not counts of the same trials, so binomial errors would be wrong. Absent beats
  misleading.
- **Truncation measured per dataframe.** The grid step is needed during the same pass that uses it.
  With thousands of entries per dataframe the minimum saturates; the pooled distribution remains
  recoverable from `hTrailingZeros` after merging.
- **Each tree is read once.** `scanIndexedTree()` returns the full proxy branch
  alongside the per-collision counts, so `O2ringjet` and `O2ringleadp` are not
  reopened for the column-wise analysis. Do not reintroduce a second read.
- **`__builtin_ctz` for the trailing-zero count.** It compiles to a single TZCNT
  and is bit-identical to the shift loop it replaced, which needed up to 23
  iterations.
- **Fingerprint keys stay exact.** The cumulative scan keys on the concatenated
  bit patterns themselves (`std::map<std::vector<uint32_t>, ...>`), not on a
  hash. A 64-bit hash would be roughly twice as fast but would admit a small
  false-match probability, and a tool whose entire purpose is exactness about
  bit patterns should not carry one.

## 7. Known limitations and TODOs

- **`TODO:`** The mixing axes (`kAxisPVzLow/High/Bins`, `kAxisJetPtEdges`, `kAxisCentralityEdges`)
  are hardcoded and **must be kept in sync with `axisConfigurations`** in
  `lambdaJetPolarizationIonsDerived.cxx`. They should instead be read from the dpl-config JSON.
- **`TODO:`** `MixingPool/` currently reports bin occupancy only. Extending it to reproduce the
  `SameKindPair` sliding window would let the predicted candidate distribution be compared bin by
  bin against the consumer's own
  `EventMixingQA/CollLoopOutcome/hMixedEventLeadPCandidates` -- two independent measurements of the
  same quantity, one from raw ROOT and one from inside the task. Disagreement would localise a fault
  in the `FlexibleBinningPolicy` setup without reading framework source.
- A sliding-window scan of *value equality* was considered and rejected: whether two collisions share
  a stored value does not depend on their separation in the table, so sweeping window sizes would
  re-measure the same rate with worse statistics. The window sweep is only informative when applied
  to **bin occupancy**, which is what the TODO above proposes.
- The O2 truncation masks quoted in section 2.1 remain **unverified** against O2 source.