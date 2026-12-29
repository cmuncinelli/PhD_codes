# ConsumerResultsHY

**Post-processing of derived-data consumers that already ran on Hyperloop.**

Some datasets are too large to run the consumer on locally, so Hyperloop (HY) runs it. What we download is then only a
collection of `AnalysisResults.root` files, one per HY job: no AO2Ds, no local consumer. These scripts turn that
collection into the same `ConsumerResults_*.root` files that a local consumer writes, and the macros of the
[parent folder](../README.md) read them with no change.

For trains whose AO2Ds we download and process ourselves, see [`DerivedDataHY/`](../DerivedDataHY/README.md).

---

## Usage

On the machine that stores the train (jarvis15), with the O2 environment loaded:

```bash
./download_consumer_results.sh 839031                  # 1. creates the folder and an empty alien_paths.txt
# 2. paste the AliEN paths of the train, copied from the HY interface, into alien_paths.txt
./download_consumer_results.sh 839031                  # 3. downloads, merges and splits
../DerivedDataHY/run_all_wagons.sh --hy-results        # 4. post-processing
```

Step 3 can be interrupted and run again: only the missing files are downloaded. It ends with a summary, whose `Status`
is `COMPLETE` or `INCOMPLETE`. If the files still missing were only too slow, add `--slow-download`. Run it inside `tmux` or `screen`, since a full train takes long.

| File | You edit or call it? | What it is |
|---|---|---|
| [`consumer_registry.conf`](consumer_registry.conf) | Edit | The trains. Same columns as [`train_registry.conf`](../DerivedDataHY/README.md#train_registryconf) |
| [`hy_wagons.conf`](hy_wagons.conf) | Edit | What the wagon IDs and the subwagon names mean |
| [`download_consumer_results.sh`](download_consumer_results.sh) | Call | The whole chain, up to the `ConsumerResults` files |
| [`split_consumer_results.sh`](split_consumer_results.sh) | Called by the one above | Compiles and runs `splitConsumerResults.cxx`. Call it by hand after editing `hy_wagons.conf` |

| [`find_nonfinite.sh`](find_nonfinite.sh) | Called by `download_consumer_results.sh` | Looks for NaN values, and for the files they come from. Can be called by hand on a merged wagon |

The download scripts themselves are shared with `DerivedDataHY/`, in [`common/`](../common).

## What is in the files

HY names the folders of an `AnalysisResults.root` after the subwagon and the wagon ID:

```
lambdajetpolarizationionsderived[_<SUBWAGON>]_id<WAGON_ID>
```

**Wagon IDs.** The two species ran as two wagons, which HY merged into the same train, so every file holds both.

| Train | Wagon | ID | Species |
|---|---|---|---|
| 839031 | `JetPolDerived-Lambda` | 73069 | `JustLambda` |
| 839031 | `JetPolDerived-AntiLambda` | 73070 | `JustAntiLambda` |

**Subwagons.** Each one is a configuration that we would otherwise run as a separate local config.

| Subwagon | Becomes `ConsumerResults_<SPECIES>...` | What it is |
|---|---|---|
| (none) | `.root` | the bare configuration |
| `ANcuts` | `_analysisCuts.root` | the consumer's default analysis-level cuts |
| `mixJet` | `_MixedEventProxies.root` | event mixing |
| `ringZ` | `_useRingZ.root` | the longitudinal ring, $R_z$ |
| `ringZMixJet` | `_useRingZ_MixedEventProxies.root` | both |

These IDs are written nowhere else: they come from the HY interface, by hand, like `alien_paths.txt`. For a new train,
add its row to `consumer_registry.conf` and its `species` lines (and new subwagons, if any) to `hy_wagons.conf`.

> **The species is checked against the data.** $\Lambda$ candidates have Armenteros $\alpha>0$ and $\bar\Lambda$ candidates
> $\alpha<0$, so the split compares the mean $\alpha$ of `SelectionFlow/h2dArmenterosAnalysisCuts` with the species given to
> that ID, and writes nothing if they disagree. The plot is booked only with the analysis-level cuts on: a wagon with no
> such subwagon gets a warning instead. Swapped IDs would otherwise go unnoticed, as no object name carries the species.

## Folder structure

There is no wagon subfolder (`WAGON_SHORTNAME` is `-` in the registry), since one file holds every wagon:

```
~/RingPol/LF_LHC26_pass1_LambdaJetPol/
|-- alien_paths.txt                # <- you fill this in (paste from HY)
|-- download_ledger.txt            # index <-> grid folder of every file
|-- AnalysisResults/               # the individual files, kept for traceability
|-- AllSubwagons_merged.root       # all of them, merged by hadd
|-- AnalysisResults_merged.root    # link to the QA of the train that produced the derived data (830776)
|-- excluded_files.txt            # <- optional, by hand: files to leave out of the merge
|-- nonfinite_report.txt          # only if the merged file holds NaN values
|-- hadd.log                      # of the last merge
|-- download_summary_*.log
|-- results_consumer/              # ConsumerResults_*.root, split from AllSubwagons_merged.root
+-- results_*/                     # the output of each macro, as for any other wagon
```

If a second train ever runs on the same dataset, give it a `WAGON_SHORTNAME`, and so a subfolder of its own. The
scripts refuse to put two trains in one folder.

## Design notes

**Merge once, instead of reading the individual files every time.** ROOT has no `TChain` for histograms. A layer that
imitates one would sum every object over more than a thousand files each time a macro reads it. `AllSubwagons_merged.root`
is that sum, done once. The individual files stay on disk, and row `N` of the ledger says which HY job
`AnalysisResults_N.root` came from.

**Only the merged file of each job is downloaded.** An HY job folder looks like this:

```
hy_7060571/
|-- 0001/                  # pieces of the job...
|-- 0002/
+-- AnalysisResults.root   # ...already merged here by HY
```

Taking the numbered folders too, as the AO2D workflow does, would count their events twice.

**NaN values.** One candidate filled with a NaN makes its bin NaN, and `hadd` carries it into the merged file. The entries
then look right, but the mean of the profile is NaN, and a 2D map with one such bin is drawn with no color at all. So the
merged file is searched for them and, if there are any, so is every individual file. `nonfinite_report.txt` lists each
object with the position of its first bad bin, over- and underflows included, which helps to tell what was NaN: a NaN used
as an axis variable falls in the overflow, while one used as the profiled quantity spoils a normal bin.

To merge without the files that hold them, write their ledger indices in `excluded_files.txt`, one per line (anything after
the index is a comment), and run `download_consumer_results.sh` again. Nothing is excluded automatically, since it discards
good candidates as well: it makes sense for a few files, and otherwise the train has to run again with a corrected consumer.

**Lost files.** Nothing is merged while a file of the ledger is missing. If one is really lost on the grid, merge the others
and split by hand:

```bash
../common/merge_analysis_results.sh <WORK_DIR> --output AllSubwagons_merged.root --jobs 16 --allow-missing
./split_consumer_results.sh <WORK_DIR>
```

**What train 839031 does not have**, compared with a wagon processed locally, and so is skipped in
`auxiliarySummaryPlots`: `BothHyperons`, mixed events with the analysis-level cuts
(`_MixedEventProxies_analysisCuts`), the other proxy distortions (random, rotated, perpendicular... jets), the resampled
mixed events, and the `_maxCent50` files that `ProofOfConcept/` reads for its data side.
