# Geometric phase closure in GMTSAR (GMTSAR-CR)

We observe a systematic variation in closure phase along the flight direction in three Sentinel-1 interferograms over the Monte Cristo Range, Nevada. The data are coregistered to a common radar grid and processed with the original pairwise formulation of [GMTSAR at revision 0dfe81df](https://github.com/gmtsar/gmtsar/tree/0dfe81dfc45beab3ed7709757b8ed11ba7b86c31) (GMTSAR-OP).

We trace the pattern to the geometric phase removed from each interferogram. In the pairwise calculation, AB and AC use the nominal range axis of A, while BC uses that of B. At the same coregistered pixel, the modeled range to C can therefore differ between AC and BC. These contributions need not cancel in AB + BC − AC.

We modify only [phasediff.c](phasediff.c), the GMTSAR routine that forms differential interferograms. Our implementation (GMTSAR-CR) evaluates all ranges to the same ground point on the common reference grid. Each acquisition contributes the same modeled range with opposite signs around a loop, so the geometric phase cancels. The observed closure phase can still contain scattering and processing effects.

## Main improvements

- Use a single reference PRM to define the target for every pair in the stack.
- Use precise orbit state vectors to solve for the zero-Doppler time at midrange on each azimuth line, avoiding interpolation of baseline parameters from three positions.
- Correct the sampling indices for topography and model phase grids and guard against unsupported line offsets.
- Resample the real and imaginary components separately in the long-baseline range-shift correction.
- Allow model phase removal without a topography grid.

The source header records additional changes to the baseline approximation and numerical checks. This unofficial research implementation is tested on Sentinel-1 data.

> Use `-orbit -ref super.PRM` together. Keep the same reference PRM for every pair.

## Example data

The three acquisitions span the May 15, 2020 Monte Cristo Range earthquake. Image **B** serves as the common reference.

| Image | Acquisition date | Satellite | Relative orbit | Direction | Subswath |
|:---:|:---|:---|:---:|:---|:---:|
| A | 2020-04-23 | Sentinel-1B | 71 | Descending | IW3 |
| B | 2023-04-02 | Sentinel-1A | 71 | Descending | IW3 |
| C | 2023-04-14 | Sentinel-1A | 71 | Descending | IW3 |

**Study area** — 118.456°–117.311° W, 37.463°–38.758° N. All three pairs use the same radar grid and the 30 m Copernicus DEM.

## Build and run

Replace `gmtsar/phasediff.c` in a separate, configured GMTSAR checkout with [phasediff.c](phasediff.c). From a fresh copy of this repository, run the following in Bash with GMTSAR on PATH and `GMTSAR_SRC` pointing to that checkout.

```bash
make -C "$GMTSAR_SRC/gmtsar" phasediff
cp "$GMTSAR_SRC/gmtsar/phasediff" .
```

Place the assembled IW3 VV frames (`.xml`, `.tiff`) and precise orbits (`.EOF`) listed in [data.in](data.in) in `raw/`, and the DEM in `topo/dem.grd`. Match the frame stems to your files. Keep B first in `data.in` and as `master_image` in [config.s1a.txt](config.s1a.txt). [intf.in](intf.in) lists AB, BC and AC.

```bash
(
  set -e
  (cd raw && ln -s ../data.in ../topo/dem.grd . && preproc_batch_tops_esd.csh data.in dem.grd 2 1)

  # Pass the same reference to phasediff for all pairs, including AC.
  mkdir cr_bin
  awk '$1=="phasediff" && $2=="$argv" {
    print "    if ( -e S1_20230402_ALL_F3.LED == 0 ) ln -s ../../raw/S1_20230402_ALL_F3.LED ."
    print "    ../../phasediff $argv -orbit -ref ../../raw/S1_20230402_ALL_F3.PRM"
    found=1; next
  } {print} END {exit !found}' "$(command -v intf.csh)" > cr_bin/intf.csh
  chmod +x cr_bin/intf.csh
  PATH="$PWD/cr_bin:$PATH" intf_tops.csh intf.in config.s1a.txt
)
```

The local `intf.csh` leaves the installed GMTSAR scripts unchanged. The batch run produces wrapped interferograms in `intf_all/*/phasefilt.grd` before geocoding and masking.

## Observed results

The broad curvature in the original closure map largely disappears with GMTSAR-CR. The peak-to-peak variation of the mean closure profile along azimuth decreases from **1.181 to 0.053 rad**. Both rows use the same color scales.

![Three interferograms and their closure for the original pairwise model and the common-reference model](comparison.jpg)

| Method | Peak-to-peak variation of the mean azimuth profile |
|---|---:|
| GMTSAR-OP · original pairwise model | 1.181 rad |
| GMTSAR-CR · common reference grid | 0.053 rad |

The maps show archived observations after filtering and complex geocoding. Each pair map uses the CR result as its constant phase reference. Closure is computed independently from the original pair phases as wrap(AB + BC − AC), then centered by its circular mean on the common mask. The profile uses circular means in 10-km strips along azimuth. The ±1.5 rad limit applies only to the closure color scale.

Contains modified Copernicus Sentinel data (2020, 2023). Terrain background from the Copernicus DEM.

## Attribution and license

The original GMTSAR authors and modification history are listed in the source header. This project is distributed under the [GNU General Public License v3](LICENSE.TXT).
