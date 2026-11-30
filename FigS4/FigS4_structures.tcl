# Figure S4a-b: structure superpositions. Run from the repository root: vmd -dispdev text -e FigS4/FigS4_structures.tcl
axes location off; display projection Orthographic; color Display Background white
display depthcue off; display antialias on
color change rgb 0 0.0941 0.5725 0.8157

proc cartoon {m sel color} {
  mol representation NewCartoon 0.30 20 4.0
  mol color ColorID $color; mol selection $sel; mol material Opaque; mol addrep $m
}
proc tachyon {p} {
  set bin "$::env(VMDDIR)/tachyon_[vmdinfo arch]"
  render Tachyon FigS4/FigS4_$p.dat "\"$bin\" %s -aasamples 12 -res 1500 1200 -format TARGA -o FigS4/FigS4_$p.tga"
  file delete FigS4/FigS4_$p.dat
}
proc view {} { display resetview; rotate z by 40; rotate x by -25; rotate y by 12; scale by 1.2 }

# Panel a: C1 (blue) on TfiA (orange)
set m [mol new FigS4/structures/C1_TfiA.pdb]
mol delrep 0 $m; cartoon $m "chain A" 0; cartoon $m "chain B" 3
view; tachyon a

# Panel b: YafQ (green) on TfiT (orange)
mol delete all
set y [mol new FigS4/structures/YafQ_aligned.pdb]; mol delrep 0 $y; cartoon $y all 7
set t [mol new FigS4/structures/TfiT.pdb]; mol delrep 0 $t; cartoon $t all 3
view; tachyon b
quit
