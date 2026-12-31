# Geometric phase closure in GMTSAR (GMTSAR-CR)

We observe a systematic variation in closure phase along the flight direction in three Sentinel-1 interferograms over the Monte Cristo Range, Nevada. The data are coregistered to a common radar grid and processed with the original pairwise formulation of [GMTSAR at revision 0dfe81df](https://github.com/gmtsar/gmtsar/tree/0dfe81dfc45beab3ed7709757b8ed11ba7b86c31) (GMTSAR-OP).

We trace the pattern to the geometric phase removed from each interferogram. In the pairwise calculation, AB and AC use the nominal range axis of A, while BC uses that of B. At the same coregistered pixel, the modeled range to C can therefore differ between AC and BC. These contributions need not cancel in AB + BC − AC.

We modify only [phasediff.c](phasediff.c), the GMTSAR routine that forms differential interferograms. Our implementation (GMTSAR-CR) evaluates all ranges to the same ground point on the stack reference grid. Each acquisition contributes the same modeled range with opposite signs around a loop, so the geometric phase cancels. The observed closure phase can still contain scattering and processing effects.

## Main improvements

- Use a single reference PRM to define the target for every pair in the stack.
- Use precise orbit state vectors to solve for the zero-Doppler time at midrange on each azimuth line, avoiding interpolation of baseline parameters from three positions.
- Correct the sampling indices for topography and model phase grids and guard against unsupported line offsets.
- Resample the real and imaginary components separately in the long-baseline range-shift correction.
- Allow model phase removal without a topography grid.

The source header records additional changes to the baseline approximation and numerical checks. This unofficial research implementation is tested on Sentinel-1 IW3 data.

> Use `-orbit -ref super.PRM` together. Keep the same reference PRM for every pair.

## Example data

The three acquisitions span the 15 May 2020 Monte Cristo Range earthquake. Image **B** serves as the stack reference.

| Image | Acquisition date | Satellite | Relative orbit | Direction | Subswath |
|:---:|:---|:---|:---:|:---|:---:|
| A | 2020-04-23 | Sentinel-1B | 71 | Descending | IW3 |
| B | 2023-04-02 | Sentinel-1A | 71 | Descending | IW3 |
| C | 2023-04-14 | Sentinel-1A | 71 | Descending | IW3 |

**Study area** — 118.456°–117.311° W, 37.463°–38.758° N. All three pairs use the same radar grid and the 30 m Copernicus DEM.

## Build

Start with a built GMTSAR source tree and the corresponding GMT development files. Set `GMTSAR_SRC` to the repository root and `GMT_PREFIX` to the GMT installation prefix. Adjust the include and library paths for your installation.

```bash
gcc -O2 -I"$GMTSAR_SRC/gmtsar" -I"$GMT_PREFIX/include/gmt" \
    phasediff.c "$GMTSAR_SRC/gmtsar/libgmtsar.a" \
    -L"$GMT_PREFIX/lib" -lgmt -lm -o phasediff_cr
```

The separate executable leaves the installed GMTSAR command unchanged.

## Run GMTSAR-CR

Start from coregistered single-look complex data. The raw directory must contain the .PRM, .SLC and .LED files for each of these stems, with matching relative file names in the PRMs.

- S1_20200423_ALL_F3
- S1_20230402_ALL_F3
- S1_20230414_ALL_F3

Use precise orbits and radar-coordinate topography on the B grid. Install C shell and GMT 6. Use absolute paths without spaces and a new output directory. Put GMT and GMTSAR (including SAT_baseline) on PATH.

```bash
RAW=/path/to/F3/raw
TOPO=/path/to/radar/topo_shift.grd

csh -f monte_cristo.csh "$RAW" "$TOPO" "$PWD/phasediff_cr" "$PWD/results_CR"
```

[monte_cristo.csh](monte_cristo.csh) copies PRMs into separate pair directories and links the SLCs and orbits. It writes real.grd, imag.grd and wrapped phase.grd for AB, BC and AC, plus an unfiltered radar-coordinate closure.grd. Allow sufficient disk space for full-resolution outputs.

The commands cover differential interferogram formation and raw closure. The archived maps additionally use multilooking (8 range, 2 azimuth), filtering, complex geocoding, masking and phase referencing. The raw inputs and downstream processing are not bundled. The script has been smoke-tested with synthetic grids. The observations come from the original processing runs.

## Observed results

The broad curvature in the original closure map largely disappears with GMTSAR-CR. The peak-to-peak variation of the mean closure profile along azimuth decreases from **1.181 to 0.053 rad**. Both rows use the same color scales.

![Three interferograms and their closure for the original pairwise model and the common-reference model](comparison.jpg)

| Method | Spatial RMS of centered closure | Peak-to-peak variation of the mean azimuth profile |
|---|---:|---:|
| GMTSAR-OP · original pairwise model | 0.375 rad | 1.181 rad |
| GMTSAR-CR · common reference grid | 0.183 rad | 0.053 rad |

The maps show archived observations after filtering and complex geocoding. Each pair map uses the CR result as its constant phase reference. Closure is computed independently from the original pair phases as wrap(AB + BC − AC), then centered by its circular mean on the common mask. The RMS uses all 3,316,444 common pixels. The ±1.5 rad limit applies only to the closure color scale. [Download the 10-km strip means](profiles.csv).

Contains modified Copernicus Sentinel data (2020, 2023). Terrain background from the Copernicus DEM.

## Attribution and license

The original GMTSAR authors and modification history are listed in the source header. This project is distributed under the [GNU General Public License v3](LICENSE.TXT).
