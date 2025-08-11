RDIRE := wilbur:PETSC/petscfem-cases/code-saturne/vgchannel/MESH/meshes
#w Synchronize wilbur "meshes" directory here
sync:
	rsync --delete -avz --stats $(RDIRE) .

#w Make a XDMF model for the VG solid
vg:
	octave-cli -qH mkcyl.m
	mv -f ./{cells,vg}.{xmf,h5} ../PROC/results

#w Describe targets
what:
	@makewhat.pl -s Makefile
