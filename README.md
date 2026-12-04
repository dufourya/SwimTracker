# SwimTracker

MATLAB tools for acquiring microscopy movies, detecting and tracking swimming
cells, estimating motion statistics, detecting tumbles, and generating
trajectory plots.

## Features

- Live microscopy preview and tagged-image capture
- Raw 8-bit or 16-bit binary movie acquisition with metadata
- Radial-symmetry or u-track-based particle detection
- Kalman-filter-based particle tracking and drift correction
- Diffusion, speed, trajectory, and behavioral statistics
- HMM-based tumble detection for supported organisms
- MATLAB figures and tab-separated table output
- R and MATLAB plotting utilities

## Repository layout

- `runTrack*.m` - run detection and tracking for one movie or all movies in a
  directory
- `runTumbleDetection*.m` - apply or learn tumble-detection models
- `plotSwimTracker.m` - plot trajectories and swim statistics
- `plotTrackDiagnostics.m` - plot object counts and tracking diagnostics
- `plotSwimTrackerTables.m` - plot data collected in result tables
- `updateMovieTable.m` - combine movie tables and metadata into an Excel file
- `r_plotting.rmd` - optional R/Tidyverse plotting workflow
- `lib/` - tracking, detection, metadata, plotting, and image-processing
  helpers
- `TrackAll/` - alternate or batch-tracking implementation
- `hmm_Tumble_models/` - pre-trained HMM models
- `microscope/` - Micro-Manager image-acquisition and live-preview tools
- `hpc/` - example scripts for cluster execution

## Requirements

The core tracking code requires MATLAB and generally uses:

- MATLAB Image Processing Toolbox
- MATLAB Parallel Computing Toolbox for local `parfor` execution
- Micro-Manager core Java libraries (`mmcorej`) for microscope acquisition
- u-track support files included in `lib/u-track/`

The repository includes MATLAB source and platform-specific MEX binaries for
some u-track and particle-detection routines. The supplied binaries may not
match every operating system or MATLAB release.

## Setup

Clone the repository and add its directories to the MATLAB path:

```matlab
cd('/path/to/SwimTracker')
addpath(genpath(pwd))
savepath
```

Run MATLAB from the directory containing a movie data set before processing.
The tracking scripts look for neighboring files and write their outputs to the
current folder.

## Tracking a movie

A movie is identified by a base filename with matching acquisition files.
For example:

```text
example.bin
example.meta
```

Track one data set:

```matlab
runTrackSingle('example', 0)
```

The second argument selects local or HPC behavior:

- `0` - run local parallel processing
- `1` - prepare for the HPC/compiled-workflow path

To process every recognized data set in the current folder:

```matlab
runTrackAll
```

The tracking configuration is set in `lib/parameters.m`. Its defaults include
radial-symmetry detection, drift correction, a maximum of 5,000 objects per
frame, and 80% of available memory for image processing.

## Main outputs

For a base name such as `example`, the scripts can produce:

- `example.rad_detection.mat` - detected particles
- `example.rad_tracking.mat` - intermediate u-track data
- `example.rad_swimtracker.mat` - tracks and calculated statistics
- `example.table.txt` - tabular track statistics
- `example.png` - trajectory and summary plots
- `example.diagnostics.png` - tracking diagnostic plot

The exact detection and tracking suffixes depend on the selected method.
Metadata is stored in a semicolon-delimited `.meta` file and describes camera,
stage, pixel size, frame interval, and acquisition settings.

## Visualization

With a processed movie in the current folder:

```matlab
plotSwimTracker('example', 0)
plotTrackDiagnostics('example', 0)
```

To combine processed tables from a directory tree:

```matlab
updateMovieTable
```

This creates `Movie_table.xlsx`.

## Microscope acquisition

The `microscope/` directory contains helpers for a Micro-Manager configuration
and the EMOSCOPE/ZENSCOPE camera setups.

After configuring Micro-Manager:

```matlab
addpath(genpath(pwd))

mmc = Initialize('zenscope');
% Or: mmc = Initialize('emoscope');

Live(mmc, 'ChannelConfigName');
```

Record a sequence with:

```matlab
metadata = sequenceAcquisition( ...
    mmc, 'example', 10, 'ChannelConfigName', 8, 1, 0);
```

Arguments are:

1. `mmc` - Micro-Manager core object
2. Base output filename
3. Runtime in seconds
4. Channel configuration name
5. Target frames per second
6. Convert frames to 8-bit (`1`) or retain the native format (`0`)
7. Crop each frame to half width and height (`1`) or retain full frames (`0`)

The acquisition helper writes a raw `.bin` file and matching `.meta` file.
The `.meta` file must remain beside the `.bin` file during tracking.

`Initialize.m` currently expects the Micro-Manager configuration files under
`<MATLAB userpath>/Microscope/config/`. Keep the files in `microscope/config/`
or update `swimTrackerFolder` and `code_path` to match your installation.

## Organism-specific models

The `hmm_Tumble_models/` directory contains pre-trained tumble models for
several organisms, including *E. coli*, *Proteus*, *Caulobacter*, *Vibrio*, and
*Pseudomonas*. Model selection is handled by `lib/parameters.m` based on the
movie name or the supplied tumble-model name.

## License

Distributed under the GNU General Public License v3.0. See [LICENSE](LICENSE).
