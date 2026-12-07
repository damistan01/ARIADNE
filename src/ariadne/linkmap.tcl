# ariadne linkmap: covalent and per-frame hydrogen-bond pairs among the atoms
# of a run's coordinate store, made the way the Pathways plugin makes them.
#
# Invoked as: vmd -dispdev text -e linkmap.tcl -args <params.tcl>
#
# params.tcl sets LM_PRMTOP, LM_NC, LM_FRAMES, LM_DONOR, LM_ACCEPTOR,
# LM_BRIDGE, LM_HCUT, LM_HANG, LM_KEYS_FILE (scene atoms, one
# "segid resid name" per line, in scene order), LM_WORK (scratch directory)
# and LM_OUT (output file).
#
# The plugin (pathways.tcl:827-889, withh 0) writes the donor + acceptor +
# bridge selection of the frame to PSF/PDB, reloads it (so coordinates are
# rounded to 0.001 A), finds hydrogen bonds with `measure hbonds hcut hang`
# on all of it, drops the hydrogens and takes the covalent bonds of what is
# left. This does the same per frame and writes, as scene positions (0-based):
#   C i j i j ...            covalent pairs (once)
#   H frame i j i j ...      hydrogen-bond pairs of each frame

set params [lindex $argv 0]
source $params

package require pathways

mol new $LM_PRMTOP type parm7 waitfor all
set molid [molinfo top]
mol addfile $LM_NC type netcdf first [lindex $LM_FRAMES 0] last [lindex $LM_FRAMES 0] waitfor all molid $molid

# Same conditional setseg as the worker, so segids match the scene.
set s [atomselect $molid all]
set seglist [lsort -unique [$s get segid]]
$s delete
if { [lsearch -exact $seglist ""] >= 0 } { setseg $molid }

set selstr "(${LM_DONOR}) or (${LM_ACCEPTOR}) or (${LM_BRIDGE})"
set snap [file join $LM_WORK "snap"]

# Build the reloaded structure once, as the plugin does per frame.
set sel [atomselect $molid $selstr frame 0]
$sel writepsf "${snap}.psf"
$sel writepdb "${snap}.pdb"
$sel delete
mol new "${snap}.psf" type psf waitfor all
set clone [molinfo top]
mol addfile "${snap}.pdb" type pdb waitfor all molid $clone

# scene key -> scene position; clone index -> scene position
set fh [open $LM_KEYS_FILE r]
set pos 0
while { [gets $fh line] >= 0 } {
    if { [string trim $line] eq "" } { continue }
    foreach {seg res nm} $line { break }
    set scenepos($seg:$res:$nm) $pos
    incr pos
}
close $fh
set nscene $pos
set all [atomselect $clone all]
set found 0
foreach seg [$all get segid] res [$all get resid] nm [$all get name] idx [$all get index] {
    if { [info exists scenepos($seg:$res:$nm)] } {
        set toscene($idx) $scenepos($seg:$res:$nm)
        incr found
    }
}
if { $found != $nscene } {
    puts "LINKMAP) ERROR: $found of $nscene scene atoms found in the plugin's selection"
    flush stdout
    exec kill -9 [pid]
}

set out [open $LM_OUT w]

# donor and acceptor atoms (scene positions)
foreach {tag str} [list D $LM_DONOR A $LM_ACCEPTOR] {
    set sel [atomselect $clone "noh and ($str)"]
    set line $tag
    foreach i [$sel get index] {
        if { [info exists toscene($i)] } { append line " $toscene($i)" }
    }
    $sel delete
    puts $out $line
}

# covalent pairs among heavy atoms (pathways.tcl:195-206 on the noh structure)
set noh [atomselect $clone "noh"]
set line "C"
set ncov 0
foreach i [$noh get index] bb [$noh getbonds] {
    foreach j $bb {
        if { $i < $j && [info exists toscene($i)] && [info exists toscene($j)] } {
            append line " $toscene($i) $toscene($j)"
            incr ncov
        }
    }
}
$noh delete
puts $out $line
puts "LINKMAP) $ncov covalent pairs among $nscene scene atoms"

set done 0
foreach frame $LM_FRAMES {
    # `mol addfile ... molid` is not honoured here; make each molecule top first.
    mol top $molid
    animate delete all $molid
    mol addfile $LM_NC type netcdf first $frame last $frame waitfor all molid $molid
    set sel [atomselect $molid $selstr frame 0]
    $sel writepdb "${snap}.pdb"
    $sel delete
    mol top $clone
    animate delete all $clone
    mol addfile "${snap}.pdb" type pdb waitfor all molid $clone
    $all frame 0
    $all update
    foreach {dlist alist hlist} [measure hbonds $LM_HCUT $LM_HANG $all] { break }
    set line "H $frame"
    foreach d $dlist a $alist {
        if { [info exists toscene($d)] && [info exists toscene($a)] } {
            append line " $toscene($d) $toscene($a)"
        }
    }
    puts $out $line
    incr done
    if { $done % 50 == 0 } { puts "LINKMAP) $done / [llength $LM_FRAMES]"; flush stdout; flush $out }
}
close $out
puts "LINKMAP) DONE $done"
quit
