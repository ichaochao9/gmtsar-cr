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

## Build

### Replace the GMTSAR source file

From this repository, set `GMTSAR_SRC` to a separate, configured and built GMTSAR checkout. The following Bash commands back up the original source and rebuild the executable in that checkout.

```bash
(
  set -e
  src="${GMTSAR_SRC:?Set GMTSAR_SRC first}/gmtsar"
  test ! -e "$src/phasediff.c.orig"
  cp "$src/phasediff.c" "$src/phasediff.c.orig"
  cp phasediff.c "$src/phasediff.c"
  make -C "$src" phasediff
)
```

After a successful build, copy the rebuilt executable into this repository with `cp "$GMTSAR_SRC/gmtsar/phasediff" ./phasediff`. To restore the original, copy the backup back to `phasediff.c` and rebuild. The source and executable retain their original names. The workflow calls the local binary with `-orbit -ref super.PRM`.

### Build a separate executable

Start with a built GMTSAR source tree and the corresponding GMT development files. Set `GMTSAR_SRC` to the repository root and `GMT_PREFIX` to the GMT installation prefix. Adjust the include and library paths for your installation.

```bash
gcc -O2 -I"$GMTSAR_SRC/gmtsar" -I"$GMT_PREFIX/include/gmt" \
    phasediff.c "$GMTSAR_SRC/gmtsar/libgmtsar.a" \
    -L"$GMT_PREFIX/lib" -lgmt -lm -o phasediff
```

## Run the Sentinel-1 TOPS stack

Run [run_tops.csh](run_tops.csh) from the repository root. It uses one stack with B (2 April 2023) first in `data.in`. Independent pairwise registration would change the experiment. The original workflow uses local wrappers for frame assembly and ESD alignment. This example substitutes the upstream GMTSAR commands and selects only the three study dates.

### Inputs

Place the following six Sentinel-1 IW SLC archives and three matching POEORB files together with a geographic `dem.grd` covering the frames in one input directory. These are the product names from the experiment.

```text
S1B_IW_SLC__1SDV_20200423T135025_20200423T135055_021272_0285FE_124D.zip
S1B_IW_SLC__1SDV_20200423T135053_20200423T135121_021272_0285FE_8064.zip
S1B_OPER_AUX_POEORB_OPOD_20200513T110751_V20200422T225942_20200424T005942.EOF

S1A_IW_SLC__1SDV_20230402T135133_20230402T135200_047918_05C21E_6B3D.zip
S1A_IW_SLC__1SDV_20230402T135158_20230402T135225_047918_05C21E_E034.zip
S1A_OPER_AUX_POEORB_OPOD_20230422T080818_V20230401T225942_20230403T005942.EOF

S1A_IW_SLC__1SDV_20230414T135133_20230414T135200_048093_05C80D_A38E.zip
S1A_IW_SLC__1SDV_20230414T135158_20230414T135225_048093_05C80D_07BD.zip
S1A_OPER_AUX_POEORB_OPOD_20230504T080845_V20230413T225942_20230415T005942.EOF

```

### Commands

Put GMTSAR (including its C shell scripts), GMT 6, Ghostscript, C shell and unzip on PATH. Use absolute paths without spaces. The working directory must not exist. Allow space for the unpacked products, aligned SLCs and full-resolution interferograms.

```bash
csh -f run_tops.csh /absolute/input /absolute/new_work
```

1. Unpack the two slices per date. Run `create_frame_tops.csh SAFE_filelist orbit.EOF pins.ll vv` in acquisition order within each date. The two pins are (−117.328660, 38.595144) and (−118.444148, 37.645680) in longitude and latitude.
2. Link the IW3 VV XML and TIFF files and the precise orbits in `F3/raw`. Run `preproc_batch_tops_esd.csh data.in dem.grd 2 1` to preprocess and coregister the stack using median ESD.
3. [prepare_topo.csh](prepare_topo.csh) projects the DEM and applies the separate topographic shift used in the test.
4. [monte_cristo.csh](monte_cristo.csh) prepares pair-specific PRMs with `SAT_baseline` and calls the modified `phasediff` for AB, BC and AC with the same reference PRM.
5. Convert the complex components to GMT native binary floats for `filter.csh`. The driver reads the four filter parameters from [config.s1a.txt](config.s1a.txt), giving `filter.csh ref.PRM rep.PRM 200 2 8 2`. The remaining settings document the test environment.

### Outputs

Under `results_CR`, each pair contains real.grd, imag.grd, phase.grd and filtered/phasefilt.grd. The driver computes wrap(AB + BC − AC) separately before and after filtering in closure.grd and closure_filtered.grd. These radar grids have different sampling and orientation. The maps below additionally use complex geocoding, masking and phase referencing.

The driver has been checked with mock GMTSAR commands and synthetic GMT grids. A full run with the original SLCs remains unverified. The observations below come from the archived experiment.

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
