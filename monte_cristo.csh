#!/bin/csh -ef
# Run in a fresh project with raw/, topo/dem.grd, phasediff and config.s1a.txt.
if ( -e SLC || -e intf || -e cr_bin || ! -x ./phasediff ) exit 1
set a = raw/s1b-iw3-slc-vv-20200423*.xml
set b = raw/s1a-iw3-slc-vv-20230402*.xml
set c = raw/s1a-iw3-slc-vv-20230414*.xml
set A = $a:t:r
set B = $b:t:r
set C = $c:t:r
set ref = S1_20230402_`echo $B | cut -c25-30`_F3

# Coregister both secondaries to B. Reuse B and its radar topography.
mkdir cr_bin
sed 's/^skip_master = .*/skip_master = 1/;s/^skip_stage = .*/skip_stage = 3,4,5,6/' config.s1a.txt > cr_bin/align.cfg
sed 's/^proc_stage = .*/proc_stage = 4/;s/^skip_stage = .*/skip_stage = 5,6/' config.s1a.txt > cr_bin/intf.cfg
p2p_processing.csh S1_TOPS $B $A config.s1a.txt
p2p_processing.csh S1_TOPS $B $C cr_bin/align.cfg
if ( ! -s topo/topo_shift.grd || ! -s SLC/$ref.PRM ) exit 1

# Pass CR options locally. AC also needs the LED of B.
set driver = `which intf.csh`
awk '$1=="phasediff" && $2=="$argv" {print "    if ( -e $CR_REF.LED == 0 ) ln -s ../../SLC/$CR_REF.LED ."; print "    phasediff $argv -orbit -ref ../../SLC/$CR_REF.PRM"; next} {print}' "$driver" > cr_bin/intf.csh
grep -q -- '-orbit -ref' cr_bin/intf.csh
chmod +x cr_bin/intf.csh
setenv CR_REF $ref
set path = ( $cwd/cr_bin $cwd $path )
rehash
p2p_processing.csh S1_TOPS $A $B cr_bin/intf.cfg
p2p_processing.csh S1_TOPS $B $C cr_bin/intf.cfg
p2p_processing.csh S1_TOPS $A $C cr_bin/intf.cfg
