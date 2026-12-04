# Ground Truth Comparison of Connectivity Methods Reveals Contradictory Directions of Seizure Propagation

Code repository for reproducing figures and statistical analyses for our manuscript on directed (effective) connectivity, seizure onset zone (SOZ) localisation, and directional network organisation in focal epilepsy across ground-truth simulations and intracranial EEG (iEEG) cohorts[cite: 1].

---

## Repository Contents

The uploaded MATLAB scripts generate key figures and analyses from the study:

| Script | Description | Key Inputs & Outputs |
| :--- | :--- | :--- |
| `Figure1_B.m` | Preprocesses and plots 10 selected channels (5 SOZ, 5 NZ) across `-5` to `+5` s relative to seizure onset for `HUP190` (Seizure 2)[cite: 1, 2]. | Loads `HUP190_Seizure2_SZ.mat` and `HUP190_Seizure2_NZ.mat` (`data`); resamples from `1024 Hz` to `500 Hz`, applies a `60 Hz` zero-phase FIR notch filter (`order = 1000`, `bw = 2 Hz`), removes channel medians, and plots time series with a common amplitude scale[cite: 2]. |
| `Figure1_C.m` | Builds a 3D multi-band (`Delta`, `Theta`, `Alpha`, `Beta`, `Gamma`, `Broad`) ictal-minus-pre-ictal connectivity difference visualisation for `HUP088` using `LMFIT`[cite: 3]. | Loads `HUP088_Conn_Pre.mat` (`Conn_Pre.LMFIT`) and `HUP088_Conn_Post.mat` (`Conn_Post.LMFIT`), averages across time windows per band, and renders stacked layers with SOZ/NZ boundary markers[cite: 3]. |
| `Figure1_D.m` | Computes and displays a `5 x 6` normalised graph-feature matrix (`IS`, `OS`, `CC`, `ECC`, `BC` across 6 frequency bands) for a single channel (`displayChannel = 1`) in `HUP088` (`LMFIT`)[cite: 4]. | Loads `HUP088_Conn_Pre.mat` and `HUP088_Conn_Post.mat`; uses Brain Connectivity Toolbox functions (`weight_conversion`, `strengths_dir`, `clustering_coef_wd`, `charpath`, `betweenness_wei`)[cite: 4]. |
| `Figure1_F.m` | Visualises a directed network topology graph from post-seizure `Broad`-band `LMFIT` connectivity for `HUP134`[cite: 5]. | Loads `HUP134_Conn_Post.mat` (`Conn_Post.LMFIT` and `label.SZ_idx` / `label.NZ_idx`), normalises signed connectivity, computes net directional flow (`outgoing - incoming`), filters nodes/edges by thresholds, and plots a `digraph`[cite: 5]. |
| `Figure2.m` | Generates raw signal traces and Morlet continuous wavelet transform (CWT) time–frequency power spectra (`1–120 Hz`) comparing simulation and HUP recordings[cite: 6]. | Loads simulation LFP files (`Spiking_model_4A_long.mat`, `Spiking_model_4B_long.mat`) and `HUP133` (Seizure 1, `512 Hz` -> `500 Hz`) / `HUP190` (Seizure 2, `1024 Hz` -> `500 Hz`) with `60 Hz` FIR notch filtering[cite: 6]. |
| `Figure3.m` | Plots pre-ictal, ictal, and ictal-minus-pre-ictal `Gamma`-band (`band index = 5`) `LMFIT` connectivity matrices for `HUP088`[cite: 7]. | Loads `HUP088_Conn_Pre.mat` and `HUP088_Conn_Post.mat`; averages `Gamma` frames across windows and renders `parula` and diverging blue-white-red difference maps with SOZ (`1:8`) and NZ (`9:54`) markers[cite: 7]. |
| `Figure4.m` | Evaluates channel-level leave-one-out (`LOO`) `KNN` (`K = 10`, Euclidean distance, dynamic class cost) classification of SOZ (`SZ`) vs. non-SOZ (`PZ + NZ`) across 13 directed estimators and 4 noise levels (`raw`, `100db`, `10db`, `0db`, 10 repetitions each)[cite: 8]. | Loads simulation graph feature files (`Data2<ALG>_AllFeature_<noise>.mat` / `...R<rep>.mat`) containing `AllFeat` and plots boxcharts + median accuracy noise trajectories[cite: 8]. |
| `Figure5.m` | Runs leave-one-patient-out (`LOPO`) `KNN` (`K = 10`, dynamic cost, 30 features) separately on HUP (`n = 56`) and Mater (`n = 10`) cohorts, plus cross-method Pearson correlations (`BH-FDR` adjusted) and stratified patient bootstrap (`20,000` samples) comparing information-theoretic vs. frequency-domain families[cite: 9]. | Loads `<PatientID>_Features.mat` containing `Label` and 13 estimator feature matrices (`GC`, `PDC`, `DTF`, `PSI`, `DC`, `GD`, `IGCI`, `CDS`, `RECI`, `ANM`, `CCE`, `DI`, `LMFIT`)[cite: 9]. |
| `Figure6.m` | Plots cross-dataset and simulation-to-clinical Pearson correlations (`r`, `p`, linear fit, and 95% confidence curve) of median balanced accuracy across the 13 directed connectivity estimators[cite: 10]. | Uses median balanced accuracy vectors for Mater, HUP, and the 1D tonic-clonic/LVFA spiking simulation across all 13 methods[cite: 10]. |
| `Figure7.m` | Compares frequency-band (`Delta`, `Theta`, `Alpha`, `Beta`, `Gamma`, `Broad`) classification performance and pairwise BIC-based Bayes Factor (`BF`) matrices across simulation and the combined 66-patient clinical cohort (`56` HUP + `10` Mater)[cite: 11]. | Loads simulation (`AllFeat`) and clinical (`<PatientID>_Features.mat`, 30 features = 6 bands × 5 graph metrics) files, evaluates per-band `KNN` (`K = 10`), and plots band accuracies alongside capped (`10+`) `BF` matrices[cite: 11]. |

---

## 13 Directed Connectivity Estimators

The scripts evaluate 13 estimators spanning three methodological families[cite: 1, 8, 9]:
* **Frequency-domain:** `GC`, `PDC`, `DTF`, `PSI`, `DC`, `GD`[cite: 8, 9]
* **Information-theoretic:** `IGCI`, `CDS`, `RECI`, `ANM`, `CCE`, `DI`[cite: 8, 9]
* **Time-domain:** `LMFIT`[cite: 1, 8, 9]

---

## Requirements

* **MATLAB** (with Statistics and Machine Learning Toolbox for `fitcknn` / `cvpartition` / `fitlm`, and Signal Processing Toolbox for `resample` / `fir1` / `filtfilt`)[cite: 2, 8, 9, 10].
* **Brain Connectivity Toolbox (BCT)** on the MATLAB path (required by `Figure1_D.m` for `weight_conversion`, `strengths_dir`, `clustering_coef_wd`, `charpath`, and `betweenness_wei`)[cite: 4].

---

## Data Paths & Configuration

Currently, folder paths in the scripts are hardcoded to local Windows paths under `G:\SEEG_reference\Code\...` (e.g., `Raw_Data_Collection`, `Features\HUP_Features_Connectivity`, `Features\Simulation_Features_Graph`, `Features\HUP_Features_Graph`, and `Features\Mater_Features_Graph`)[cite: 2, 3, 8, 9, 11].

Before running the scripts on another machine or sharing publicly:
1. Update the folder variables at the top of each script (`hupFolder`, `dataFolder`, `connectivityFolder`, `simulation2DFile`, `simulation1DFile`, `inputFolder`, `HUPFeatureFolder`, `MaterFeatureFolder`, `simulationFolder`, `materFolder`) to point to your local data directory[cite: 2, 3, 5, 6, 8, 9, 11].
2. Note that in `Figure7.m`, `simulationFolder`, `materFolder`, and `hupFolder` are each declared at the top of the configuration block—verify each path matches your local layout before running[cite: 11].
3. Ensure clinical and simulation `.mat` files follow the expected variable conventions (`data` in raw seizure files; `Conn_Pre.LMFIT` / `Conn_Post.LMFIT` and `label` in connectivity files; `AllFeat` in simulation feature files; `Label` and algorithm-named feature matrices in clinical feature files)[cite: 2, 3, 5, 8, 9].

---

## Usage

Open MATLAB, set your working directory to the repository folder, ensure required toolboxes/BCT are on your path, update the input folder paths, and run any figure script directly (e.g., `Figure5`)[cite: 4, 9]. None of the provided scripts write output files to disk; figures are rendered interactively in MATLAB[cite: 9, 11].
