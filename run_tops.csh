#!/bin/csh -f
# Run from the repository root. All processing takes place in a new directory.
if ( $#argv != 2 ) then
    echo "Usage: csh -f run_tops.csh /absolute/input /absolute/new_work"
    exit 2
endif
set repo = "$cwd"
set src = "$argv[1]"
set work = "$argv[2]"
if ( "$src" !~ /* || "$work" !~ /* ) exit 2
set cfg = "$repo/config.s1a.txt"
set exe = "$repo/phasediff"
if ( ! -x "$exe" || ! -s "$cfg" || ! -s "$src/dem.grd" ) then
    echo "Check local phasediff, config.s1a.txt and input dem.grd"
    exit 1
endif
foreach cmd ( unzip gmt create_frame_tops.csh preproc_batch_tops_esd.csh SAT_baseline dem2topo_ra.csh slc2amp_MUL.csh offset_topo filter.csh )
    which $cmd || exit 1
end
# Each group contains two consecutive SLC slices and one precise orbit.
set dates = ( 20230402 20200423 20230414 )
set orbits = ( S1A_OPER_AUX_POEORB_OPOD_20230422T080818_V20230401T225942_20230403T005942.EOF S1B_OPER_AUX_POEORB_OPOD_20200513T110751_V20200422T225942_20200424T005942.EOF S1A_OPER_AUX_POEORB_OPOD_20230504T080845_V20230413T225942_20230415T005942.EOF )
set early = ( S1A_IW_SLC__1SDV_20230402T135133_20230402T135200_047918_05C21E_6B3D S1B_IW_SLC__1SDV_20200423T135025_20200423T135055_021272_0285FE_124D S1A_IW_SLC__1SDV_20230414T135133_20230414T135200_048093_05C80D_A38E )
set late = ( S1A_IW_SLC__1SDV_20230402T135158_20230402T135225_047918_05C21E_E034 S1B_IW_SLC__1SDV_20200423T135053_20200423T135121_021272_0285FE_8064 S1A_IW_SLC__1SDV_20230414T135158_20230414T135225_048093_05C80D_07BD )
foreach n ( 1 2 3 )
    foreach file ( $early[$n].zip $late[$n].zip $orbits[$n] )
        if ( ! -s "$src/$file" ) then
            echo "Missing $file"
            exit 1
        endif
    end
end
mkdir "$work" || exit 1
cd "$work" || exit 1
mkdir -p topo F3/raw frames || exit 1
cp "$src/dem.grd" topo/dem.grd || exit 1
set raw = "$work/F3/raw"
foreach n ( 1 2 3 )
    set day = $dates[$n]
    set orb = $orbits[$n]
    mkdir "$work/frames/$day" || exit 1
    cd "$work/frames/$day" || exit 1
    mkdir slices || exit 1
    foreach stem ( $early[$n] $late[$n] )
        unzip -q "$src/$stem.zip" -d slices || exit 1
        if ( ! -d "slices/$stem.SAFE" ) exit 1
        echo "$cwd/slices/$stem.SAFE" >> SAFE_filelist
    end
    echo "-117.328660 38.595144" > pins.ll
    echo "-118.444148 37.645680" >> pins.ll
    ln -s "$src/$orb" . || exit 1
    create_frame_tops.csh SAFE_filelist "$orb" pins.ll vv || exit 1
    set xml = ( *.SAFE/annotation/*-iw3-slc-vv-*.xml )
    if ( $#xml != 1 ) exit 1
    set name = "$xml[1]:t:r"
    ln -s "$cwd/$xml[1]" "$raw/" || exit 1
    set frame = "$xml[1]:h:h"
    ln -s "$cwd/$frame/measurement/$name.tiff" "$raw/" || exit 1
    if ( ! -s "$raw/$name.tiff" ) exit 1
    ln -s "$src/$orb" "$raw/" || exit 1
    echo "${name}:$orb" >> "$raw/data.in"
end
cd "$raw" || exit 1
ln -s ../../topo/dem.grd . || exit 1
# Mode 2 processes and aligns the stack. ESD mode 1 uses the median.
preproc_batch_tops_esd.csh data.in dem.grd 2 1 || exit 1
cd "$work" || exit 1
csh -f "$repo/prepare_topo.csh" || exit 1
csh -f "$repo/monte_cristo.csh" "$raw" "$work/radar/topo_shift.grd" "$exe" "$work/results_CR" || exit 1
set args = ()
foreach key ( filter_wavelength dec_factor range_dec azimuth_dec )
    set val = ( `awk -v k="$key" '$1==k {print $3}' "$cfg"` )
    if ( $#val != 1 ) exit 1
    set args = ( $args $val )
end
set pairs = ( AB BC AC )
set a = ( 20200423 20230402 20200423 )
set b = ( 20230402 20230414 20230414 )
foreach n ( 1 2 3 )
    cd "$work/results_CR/$pairs[$n]" || exit 1
    # Preserve raw products. GMTSAR filter.csh expects native binary floats.
    mkdir filtered || exit 1
    cd filtered || exit 1
    cp ../S1*.PRM . || exit 1
    ln -s ../S1*.SLC ../S1*.LED . || exit 1
    gmt grdconvert ../real.grd -Greal.grd=bf || exit 1
    gmt grdconvert ../imag.grd -Gimag.grd=bf || exit 1
    filter.csh S1_$a[$n]_ALL_F3.PRM S1_$b[$n]_ALL_F3.PRM $args || exit 1
    if ( ! -s phasefilt.grd ) exit 1
end
cd "$work/results_CR" || exit 1
gmt grdmath AB/filtered/phasefilt.grd BC/filtered/phasefilt.grd ADD AC/filtered/phasefilt.grd SUB DUP SIN EXCH COS ATAN2 = closure_filtered.grd || exit 1
