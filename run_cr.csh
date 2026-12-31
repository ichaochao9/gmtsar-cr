#!/bin/csh -f
# Run from the repository root. Keep generated files in a fresh workspace.
set root = "$cwd"
set work = "$root/results_CR"
if ( -e "$work" || -l "$work" ) then
    echo "results_CR already exists. Use a fresh directory to protect prior results."
    exit 1
endif
set list = "$root/data.in"
if ( -s raw/data.in ) set list = "$root/raw/data.in"
if ( ! -x phasediff || ! -s "$list" || ! -s intf.in || ! -s config.s1a.txt || ! -s topo/dem.grd ) then
    echo "Check the local phasediff executable, data.in, intf.in, config.s1a.txt and topo/dem.grd."
    exit 1
endif
foreach cmd ( preproc_batch_tops_esd.csh intf_tops.csh intf.csh )
    which $cmd > /dev/null || exit 1
end
set ref = `awk '$1=="master_image" {print $3}' config.s1a.txt`
set first = `awk 'NR==1 {print "S1_" substr($1,16,8) "_ALL_F" substr($1,7,1)}' "$list"`
if ( "$ref" == "" || "$ref" != "$first" ) then
    echo "The first scene in data.in must match master_image."
    exit 1
endif
set files = ( `awk -F: 'NF==2 {print $1".xml", $1".tiff", $2}' "$list"` )
foreach f ( $files )
    if ( ! -s "raw/$f" ) then
        echo "Missing raw/$f"
        exit 1
    endif
end

mkdir "$work" || exit 1
cd "$work" || exit 1
mkdir raw topo bin || exit 1
cp "$root/intf.in" "$root/config.s1a.txt" . || exit 1
cp "$list" raw/data.in || exit 1
foreach f ( $files )
    ln -s "$root/raw/$f" raw/ || exit 1
end
ln -s "$root/topo/dem.grd" topo/dem.grd || exit 1
ln -s ../topo/dem.grd raw/dem.grd || exit 1
cd raw
preproc_batch_tops_esd.csh data.in dem.grd 2 1 || exit 1
cd ..
if ( ! -s raw/$ref.PRM || ! -s raw/$ref.LED ) then
    echo "Reference PRM or orbit missing after coregistration."
    exit 1
endif

# Intercept only intf.csh's phasediff call in this process.
# The reference LED is also needed for pairs that exclude the reference.
setenv CR_EXE "$root/phasediff"
setenv CR_REF "$work/raw/$ref"
cat > bin/phasediff << 'END'
#!/bin/sh
set -e
led=${CR_REF##*/}.LED
[ -e "$led" ] || ln -s "$CR_REF.LED" "$led"
"$CR_EXE" "$@" -orbit -ref "$CR_REF.PRM"
touch .cr_done
'END'
chmod +x bin/phasediff || exit 1
set path = ( "$work/bin" $path )
rehash
intf_tops.csh intf.in config.s1a.txt || exit 1
set expected = `awk 'NF {n++} END {print n+0}' intf.in`
set done = 0
set nonomatch
foreach pair ( intf_all/* )
    if ( -e "$pair/.cr_done" && -s "$pair/phasefilt.grd" ) @ done++
end
if ( $expected == 0 || $done != $expected ) then
    echo "Check results_CR/intf_all and use the stock intf.csh for this workflow."
    exit 1
endif
echo "Completed $done pairs in results_CR/intf_all/"
