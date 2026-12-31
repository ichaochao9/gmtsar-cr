# GMTSAR-CR

GMTSAR-CR is a research modification of [GMTSAR](https://github.com/gmtsar/gmtsar) for computing geometric phase on a common reference grid in Sentinel-1 InSAR stacks. It includes a modified `phasediff.c`, a C shell workflow and a comparison with the original model. It is an independent research contribution and is not an official GMTSAR release.

## Monte Cristo Range, Nevada

The two examples use the same Sentinel-1 IW3 acquisitions on descending track 71. A is 23 April 2020 (S1B), B is 2 April 2023 (S1A, stack reference), and C is 14 April 2023 (S1A). The study area extends from 118.4556°W to 117.3111°W and from 37.4625°N to 38.7583°N.

![Three interferograms and their closure for the original pairwise model and the common-reference model](comparison.jpg)

| Processing example | Spatial RMS of centered closure | Peak-to-peak variation of the mean azimuth profile |
|---|---:|---:|
| GMTSAR-OP · original pairwise model | 0.375 rad | 1.181 rad |
| GMTSAR-CR · common reference grid | 0.183 rad | 0.053 rad |

The maps show archived observations after filtering and complex geocoding. Each pair map uses the CR result as its constant phase reference. Closure is computed independently from the original pair phases as wrap(AB + BC − AC), then centered by its circular mean on the common mask. The RMS uses all 3,316,444 common pixels. The ±1.5 rad limit applies only to the closure color scale. [Download the 10-km strip means](profiles.csv). The broad azimuthal trend decreases substantially in this example. Local residuals remain.

Contains modified Copernicus Sentinel data (2020, 2023). Terrain background from the Copernicus DEM.

## Principle

For each reference pixel, the model assigns one slant range to each acquisition. With a fixed target and consistent orbit and timing conventions, the modeled range differences satisfy

```text
d_AB + d_BC - d_AC = (R_B - R_A) + (R_C - R_B) - (R_C - R_A) = 0.
```

This identity applies to the geometric model. Observed closure can still vary with scattering and processing. The implementation uses precise orbit information and solves for observation times at midrange on each azimuth line. Tests cover Sentinel-1 IW3 data.

## Build

The study uses [GMTSAR revision 0dfe81df](https://github.com/gmtsar/gmtsar/tree/0dfe81dfc45beab3ed7709757b8ed11ba7b86c31) as the original comparison version. Start with a built GMTSAR source tree and the corresponding GMT development files. Set `GMTSAR_SRC` to the repository root and `GMT_PREFIX` to the GMT installation prefix. Adjust the include and library paths for your installation.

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

## Single-pair example

Use prepared, coregistered SLCs and pair-specific PRMs with the usual GMTSAR baseline and height metadata. Each PRM must point to its corresponding orbit file through `led_file`. Use a radar-coordinate topography grid consistent with the stack reference. Run each pair in a separate working directory with fresh output names.

```bash
./phasediff_cr A.PRM B.PRM -topo topo_shift.grd \
    -orbit -ref super.PRM -real real_AB.grd -imag imag_AB.grd
```

For BC and AC, change the pair and output names while keeping the same `super.PRM` and topography. Using `-orbit` alone retains the pair master's range reference. 

## Attribution and license

The original authors and modification history appear in the source header. The July 2026 modifications include the orbit and common-reference calculations, changes to the pairwise range approximation, and corrections to grid indexing and complex resampling. The scientific interpretation of the individual changes in the historical fix log is separate from the closure identity above.

Distributed under the GNU General Public License, version 3. See [LICENSE.TXT](LICENSE.TXT) and the [upstream repository](https://github.com/gmtsar/gmtsar).
