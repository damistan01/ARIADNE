# ariadne coords: write per-frame coordinates of a fixed scene of atoms.
#
# Invoked as: vmd -dispdev text -e coords.tcl -args <params.tcl>
#
# params.tcl sets CO_PRMTOP, CO_NC, CO_DIR, CO_FRAMES, CO_RADIUS and either
#   CO_KEYS_FILE  -- an existing scene: one "segid resid name" per line, in
#                    scene order; every key must resolve to exactly one atom;
# or
#   CO_PATH_KEYS  -- path atoms (same format) around which a new scene is
#                    built: whole residues within CO_RADIUS of any of them,
#                    heavy atoms only, water excluded. scene.pdb is written.
# Each frame becomes CO_DIR/fNNNNNN.f32 (float32 little-endian x y z).

set params [lindex $argv 0]
source $params

package require pathways

mol new $CO_PRMTOP type parm7 waitfor all
set molid [molinfo top]
mol addfile $CO_NC type netcdf first [lindex $CO_FRAMES 0] last [lindex $CO_FRAMES 0] waitfor all molid $molid

# Same conditional setseg as the worker, so segids match paths.csv.
set s [atomselect $molid all]
set seglist [lsort -unique [$s get segid]]
$s delete
if { [lsearch -exact $seglist ""] >= 0 } {
    setseg $molid
}

proc read_keys { file } {
    set fh [open $file r]
    set keys {}
    while { [gets $fh line] >= 0 } {
        if { [string trim $line] ne "" } { lappend keys $line }
    }
    close $fh
    return $keys
}

# key -> index for every heavy atom, built once.
set all [atomselect $molid "all"]
foreach seg [$all get segid] res [$all get resid] nm [$all get name] idx [$all get index] {
    set lookup($seg:$res:$nm) $idx
}
$all delete

proc resolve { keys } {
    global lookup
    set out {}
    foreach line $keys {
        foreach {seg res nm} $line { break }
        if { ![info exists lookup($seg:$res:$nm)] } {
            puts "COORDS) ERROR: atom $seg:$res:$nm not found in the topology"
            flush stdout
            exec kill -9 [pid]
        }
        lappend out $lookup($seg:$res:$nm)
    }
    return $out
}

if { [info exists CO_KEYS_FILE] } {
    set indices [resolve [read_keys $CO_KEYS_FILE]]
    set sel [atomselect $molid "index $indices"]
    # atomselect returns atoms in index order; keep the scene's own order.
    set order $indices
} else {
    set centre [resolve [read_keys $CO_PATH_KEYS]]
    set sel [atomselect $molid "(same residue as (within $CO_RADIUS of (index $centre))) and noh and not water"]
    set order [$sel get index]
    $sel writepdb [file join $CO_DIR "scene.pdb"]
}
$sel delete
set sel [atomselect $molid "index $order"]
set sorted [$sel get index]
# position of each wanted atom inside the sorted selection
set i 0
foreach idx $sorted { set pos($idx) $i; incr i }
set perm {}
foreach idx $order { lappend perm $pos($idx) }
puts "COORDS) scene of [llength $order] atoms; [llength $CO_FRAMES] frame(s)"

set done 0
foreach frame $CO_FRAMES {
    animate delete all $molid
    mol addfile $CO_NC type netcdf first $frame last $frame waitfor all molid $molid
    $sel frame 0
    $sel update
    set xyz [$sel get {x y z}]
    set values {}
    foreach p $perm {
        lappend values {*}[lindex $xyz $p]
    }
    set out [file join $CO_DIR [format "f%06d.f32" $frame]]
    set fh [open "${out}.tmp" w]
    fconfigure $fh -translation binary
    puts -nonewline $fh [binary format "r*" $values]
    close $fh
    file rename -force "${out}.tmp" $out
    incr done
    if { $done % 50 == 0 } { puts "COORDS) $done / [llength $CO_FRAMES]" }
}
puts "COORDS) DONE $done"
quit
