#!/bin/csh -f
# Adapted from the IW3 test. Run in the project root with F3/raw and topo/dem.grd.
set m = S1_20230402_ALL_F3
foreach f ( F3/raw/$m.PRM F3/raw/$m.LED F3/raw/$m.SLC topo/dem.grd )
    if ( ! -s "$f" ) then
        echo "Missing $f"
        exit 1
    endif
end
mkdir radar || exit 1
cd radar || exit 1
cp ../F3/raw/$m.PRM master.PRM || exit 1
ln -s ../F3/raw/$m.LED . || exit 1
ln -s ../F3/raw/$m.SLC . || exit 1
ln -s ../topo/dem.grd . || exit 1
dem2topo_ra.csh master.PRM dem.grd || exit 1
if ( ! -s topo_ra.grd ) exit 1
slc2amp_MUL.csh master.PRM amp.grd 200 2 2 2 || exit 1
offset_topo amp.grd topo_ra.grd 0 0 16 topo_shift.grd || exit 1
gmt grdinfo topo_shift.grd || exit 1
