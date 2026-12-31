#!/bin/csh -f
# GMTSAR-CR, Sentinel-1 IW3, descending track 71. B is the stack reference.
if ( $#argv != 4 ) then
    echo "Usage: csh -f monte_cristo.csh raw_dir topo_shift.grd phasediff_cr new_output_dir"
    echo "Use absolute paths and put GMTSAR and GMT on PATH."
    exit 2
endif
set raw = "$argv[1]"
set topo = "$argv[2]"
set exe = "$argv[3]"
set out = "$argv[4]"
foreach f ( "$raw" "$topo" "$exe" "$out" )
    if ( "$f" !~ /* ) then
        echo "Absolute path required for $f"
        exit 2
    endif
end
if ( ! -x "$exe" || ! -s "$topo" ) then
    echo "Check phasediff_cr executable and radar topography"
    exit 2
endif
set scenes = ( S1_20200423_ALL_F3 S1_20230402_ALL_F3 S1_20230414_ALL_F3 )
foreach s ( $scenes )
    foreach ext ( PRM SLC LED )
        if ( ! -s "$raw/$s.$ext" ) then
            echo "Missing $raw/$s.$ext"
            exit 2
        endif
    end
end
mkdir "$out" || exit 1
set first = ( 1 2 1 )
set second = ( 2 3 3 )
set pairs = ( AB BC AC )
foreach k ( 1 2 3 )
    set pair = $pairs[$k]
    mkdir "$out/$pair" || exit 1
    cd "$out/$pair" || exit 1
    foreach s ( $scenes )
        cp "$raw/$s.PRM" . || exit 1
        ln -s "$raw/$s.SLC" . || exit 1
        ln -s "$raw/$s.LED" . || exit 1
    end
    cp "$scenes[2].PRM" super.PRM || exit 1
    set i = $first[$k]
    set j = $second[$k]
    set a = "$scenes[$i].PRM"
    set b = "$scenes[$j].PRM"
    SAT_baseline "$a" "$b" > pair.txt || exit 1
    SAT_baseline "$a" "$a" > self.txt || exit 1
    grep -q baseline_start pair.txt || exit 1
    tail -n 9 pair.txt >> "$b" || exit 1
    grep height self.txt >> "$a" || exit 1
    echo "GMTSAR-CR $pair $a $b"
    "$exe" "$a" "$b" -topo "$topo" -real real.grd -imag imag.grd -orbit -ref super.PRM || exit 1
    gmt grdmath imag.grd real.grd HYPOT 0 NAN 0 MUL imag.grd real.grd ATAN2 ADD = phase.grd || exit 1
end
cd "$out" || exit 1
# Wrap AB + BC - AC. Exclude zero-amplitude samples before interpreting phase.
gmt grdmath AB/phase.grd BC/phase.grd ADD AC/phase.grd SUB DUP SIN EXCH COS ATAN2 = closure.grd || exit 1
