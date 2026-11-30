# Figure S3a: YafQ-C1 complex. Run from the repository root:
# vmd -dispdev text -e FigS3/FigS3_structure.tcl
mol new FigS3/YafQ_C1.pdb type pdb waitfor all
mol delrep 0 top
display projection Orthographic; color Display Background white; axes location Off
display depthcue off; display shadows on; display ambientocclusion on; display antialiasing on
color change rgb 3 0.902 0.624 0.0
color change rgb 0 0.0 0.447 0.698

mol ssrecalc top
mol representation "NewCartoon 0.26 16 4.1"; mol material AOChalky
mol color ColorID 3; mol selection "chain A"; mol addrep top
mol color ColorID 0; mol selection "chain B"; mol addrep top
display resetview
molinfo top set rotate_matrix [list {{-0.885 -0.446 0.131 0} {-0.462 0.813 -0.355 0} {0.053 -0.375 -0.926 0} {0 0 0 1}}]
scale to 0.0205
render Tachyon FigS3/FigS3_a.dat "\"$::env(VMDDIR)/tachyon_[vmdinfo arch]\" %s -aasamples 12 -res 1200 1200 -format TARGA -o FigS3/FigS3_a.tga"
file delete FigS3/FigS3_a.dat
quit
