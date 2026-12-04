# ariadne worker.
#
# Runs the stock Pathways plugin over an explicit list of trajectory frames.
# Makes no decisions and computes no derived quantities: it drives the plugin
# and preserves the raw artifacts for Python to parse.
#
# Invoked as: vmd -dispdev text -e worker.tcl -args <chunkdir>

# `-dispdev text` removes DISPLAY from VMD's Tcl env array outright, whatever
# the parent environment holds -- so that flag, not the parent env, is what
# actually forces the plugin's headless path. This guard therefore fires only
# when the worker is launched in graphics mode, which is the misuse worth
# catching: there the plugin renders per frame (pathways.tcl:833-835, 979-991).
if { [info exists env(DISPLAY)] } {
    puts "WORKER) ERROR: running in graphics mode; refusing to run."
    puts "WORKER)        Launch with -dispdev text. In graphics mode the plugin"
    puts "WORKER)        renders every frame, which is slow and unreliable."
    exit 1
}

set chunkdir [lindex $argv 0]
if { $chunkdir eq "" } {
    puts "WORKER) ERROR: no chunk directory given"
    exit 1
}
source [file join $chunkdir "params.tcl"]

# Record the donor and acceptor atom indices (1-based) within the pruned
# subsystem, so Python can replicate the plugin's terminal trimming.
proc write_da_indices { pdb outfile dstr astr } {
    set m [mol new $pdb type pdb waitfor all]
    set ds [atomselect $m $dstr]
    set as [atomselect $m $astr]
    set dlist {}
    foreach i [$ds get index] { lappend dlist [expr {$i + 1}] }
    set alist {}
    foreach i [$as get index] { lappend alist [expr {$i + 1}] }
    $ds delete
    $as delete
    mol delete $m
    set fh [open $outfile "w"]
    puts $fh $dlist
    puts $fh $alist
    close $fh
}

package require pathways

# Frames are loaded one at a time, so PT_FRAMES may come in any order (the
# coarse-to-fine halving order deals them out of sequence) and a worker holds
# a single frame in memory however far apart its frames are.
mol new $PT_PRMTOP type parm7 waitfor all
set molid [molinfo top]
puts "WORKER) [llength $PT_FRAMES] frame(s) to compute, loaded one at a time"

# With withh = 0 the plugin converts its hydrogen-bond list through selection
# strings of the form "segid $s and resid $r and name $n" (pathways.tcl:796,
# aip2dp/dp2aip). AMBER topologies carry no segid, so those become
# "segid {} and ..." which VMD cannot parse and every frame dies.
#
# setseg is the plugin's own documented remedy: it copies chain into segid
# wherever segid is empty (pathways.tcl:470-502). Applied only when segids are
# actually missing, so systems that already define them are left untouched.
# This relabels atoms; it does not touch coordinates, bonds or parameters.
# It runs once, after the first frame is loaded, and persists across frames.
proc apply_setseg { molid } {
    set segsel [atomselect $molid all]
    set seglist [lsort -unique [$segsel get segid]]
    $segsel delete
    if { [lsearch -exact $seglist ""] >= 0 } {
        puts "WORKER) Empty segids present; applying setseg (chain -> segid)"
        setseg $molid
        set segsel [atomselect $molid all]
        puts "WORKER) segids now: [lsort -unique [$segsel get segid]]"
        $segsel delete
    }
}

# Write the coordinates of every atom in the plugin's pruned PDB as float32
# little-endian x y z triples. Atom order is the PDB's, which is the order
# atom_index counts in, so Python can draw and measure paths per frame.
proc write_pruned_xyz { pdb outfile } {
    set in [open $pdb "r"]
    set values {}
    while { [gets $in line] >= 0 } {
        if { [string match "ATOM*" $line] || [string match "HETATM*" $line] } {
            lappend values [string trim [string range $line 30 37]] \
                           [string trim [string range $line 38 45]] \
                           [string trim [string range $line 46 53]]
        }
    }
    close $in
    set tmp "${outfile}.tmp"
    set out [open $tmp "w"]
    fconfigure $out -translation binary
    puts -nonewline $out [binary format "r*" $values]
    close $out
    file rename -force $tmp $outfile
}

set tsv [open [file join $chunkdir "frames.tsv"] "a"]
set wrote_ref 0
set segset 0

foreach frame $PT_FRAMES {

    set prefix [file join $chunkdir [format "f%06d" $frame]]
    set t0 [clock milliseconds]

    animate delete all $molid
    mol addfile $PT_NC type netcdf first $frame last $frame waitfor all molid $molid
    if { !$segset } {
        apply_setseg $molid
        set segset 1
    }

    set status "ok"
    if { [catch {
        eval pathways [list \
            "-d" $PT_DONOR \
            "-a" $PT_ACCEPTOR \
            "-b" $PT_BRIDGE \
            "-mol" $molid \
            "-frame" 0 \
            "-o" $prefix \
            "-debug" "1" \
            "-rnd" "none"] $PT_PARGS
    } err] } {
        puts "WORKER) ERROR on frame $frame: $err"
        set status "error"
    }

    # Count atoms in the pruned subsystem the plugin actually solved on.
    set natoms 0
    if { [file exists "${prefix}.pdb"] } {
        set fh [open "${prefix}.pdb" "r"]
        while { [gets $fh line] >= 0 } {
            if { [string match "ATOM*" $line] || [string match "HETATM*" $line] } {
                incr natoms
            }
        }
        close $fh
    }

    # Keep one reference copy of the frame-invariant artifacts.
    if { !$wrote_ref && [file exists "${prefix}.pdb"] } {
        file copy -force "${prefix}.pdb" [file join $chunkdir "ref.pdb"]
        if { [file exists "${prefix}.cb"] } {
            file copy -force "${prefix}.cb" [file join $chunkdir "ref.cb"]
        }
        write_da_indices [file join $chunkdir "ref.pdb"] \
                         [file join $chunkdir "ref.da"] \
                         $PT_DONOR $PT_ACCEPTOR
        set wrote_ref 1
    }

    if { $PT_COORDS && $status eq "ok" && [file exists "${prefix}.pdb"] } {
        if { [catch { write_pruned_xyz "${prefix}.pdb" "${prefix}.xyz" } err] } {
            puts "WORKER) WARNING: could not write coordinates for frame $frame: $err"
        }
    }

    # Discard the bulky per-frame artifacts; keep 1.out, .hb and .xyz.
    foreach ext {".pdb" ".psf" ".cb" "2.out"} {
        file delete -force "${prefix}${ext}"
    }

    # The plugin leaves one extra molecule per call when headless
    # (the pruned clone at pathways.tcl:829/851).
    while { [llength [molinfo list]] > 1 } {
        mol delete top
    }

    set elapsed [expr {([clock milliseconds] - $t0) / 1000.0}]
    puts $tsv "$frame\t$natoms\t$status\t$elapsed"
    flush $tsv
    puts "WORKER) frame $frame done in ${elapsed}s (status $status)"
}

close $tsv

set fh [open [file join $chunkdir "DONE"] "w"]
puts $fh "ok"
close $fh

quit
