# Figure S5c: FicA-FicT complex (frame at 85% of the 150 ns trajectory). Run from the repository root:
# vmd -dispdev text -e FigS5/FigS5_structure.tcl
mol new FigS5/FicA_FicT.pdb type pdb waitfor all
mol delrep 0 top
display projection Orthographic; color Display Background white; axes location Off
display depthcue off; display shadows on; display ambientocclusion on; display antialiasing on
color change rgb 7 1.0 1.0 1.0
color change rgb 4 1.00 0.840 0.00
color change rgb 10 0.09 0.75 0.81

proc add {rep color sel material} {
  mol representation $rep; mol color ColorID $color; mol selection $sel; mol material $material; mol addrep top
}
add "NewCartoon 0.30 16 4.1" 0 "chain A" AOChalky
add "NewCartoon 0.30 16 4.1" 1 "chain T" AOChalky
add "VDW 0.6 25" 7 "chain T and resid 31 and noh" Opaque
add "VDW 0.6 25" 4 "chain A and resid 28 and noh" Opaque
add "Licorice 0.40 25 25" 10 "chain A and resid 103 107 109 116 117 and noh" Opaque
mol ssrecalc top
display resetview; scale by 1.4; rotate x by -20; rotate y by 180
render Tachyon FigS5/FigS5_c.dat "\"$::env(VMDDIR)/tachyon_[vmdinfo arch]\" %s -aasamples 12 -res 672 848 -format TARGA -o FigS5/FigS5_c.tga"
file delete FigS5/FigS5_c.dat
quit
