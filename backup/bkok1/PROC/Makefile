default: run

cd:
	octave-cli -qH proc16.m

## RESU := pirayu:/share/storage/mstorti/PETSC/petscfem-cases/code-saturne/fsi/embedrot/RESU
## LOG := $(RESU)/20211123-1144/slurm-121028.out ## freq=0.8

LOG := urubu:/share/storage/mstorti/PETSC/petscfem-cases/code-saturne/fsi/embedrot/DATA/nohup.log
cpy:
	scp $(LOG) nohup.log

cpy3b:
	cd `resu.pl RESU` ; cp ../../DATA/nohup.log . ; \
		lcx xprtcl.h5 nohup.log; rm nohup.log

cpy3:
	cp `resu.pl RESU`/slurm*.out nohup.log
	cp `resu.pl RESU`/xprtcl.h5 .
	lcx  nohup.log xprtcl.h5
	rm nohup.log xprtcl.h5

DIRE := /share/storage/mstorti/PETSC/petscfem-cases/code-saturne/fsi/embedrot/PROC/
get3b: 
##	ssh pirayu make -C $(DIRE) cpy3
	ssh urubu make -C $(DIRE) cpy3
	traer ; tar xvf ~/llevar.tar

get3: 
	traer ; tar xvf ~/llevar.tar

#w Clean frames
fclean:
	shopt -s nullglob ; rrm -rf frames/*.jpg

RDIRE := wilbur:/home/mstorti/PETSC/petscfem-cases/code-saturne/freesurf/fa#w Make the video
video:
	rrm -f sphere.mp4
	ffmpeg -i frames/frame.%04d.jpg -q:v 4 sphere.mp4
	lcx sphere.mp4

ifeq ($(HOSTNAME),wilbur)
NP := -n 4
else ifeq ($(HOSTNAME),urubu)
NP := -n 12
endif

#w Do visualization w/Octave
viz:
##	octave -qH proc34.m
	mpiexec $(NP) octave-cli -qH --eval "mkvideo=1; proc34" 

#w Do the complete viz cycle
viz2:
	$(MAKE) fclean viz video

RDIRE := /share/storage/mstorti/PETSC/petscfem-cases/code-saturne/freesurf/embedvof2/RESU
#w Copy the xprtcl.h5 file from urubu
getr:
	rrm -f xprtcl.h5 
	ssh pirayu make -C $(RDIRE) RUNID=$(RUNID) cpyr
	traer ; tar xvf ~/llevar.tar

## Binary tree stuff
AEDTOOLS := ./aedtools
CPP := util_btree.cpp util.cpp util_tree.cpp

CPPTOOLS := $(wildcard $(AEDTOOLS)/*.cpp)
HPPTOOLS := $(wildcard $(AEDTOOLS)/*.hpp)
SRCS := $(HPPTOOLS) $(CPPTOOLS)

## PROG := programsol
PROG := trybt
prog: $(PROG).bin

OPTS := -O3 -funroll-loops
## OPTS := -g3 -O0 -Wall -std=gnu++11
## USERFS := ../../../userfunsopt
$(PROG).bin: $(PROG).cpp $(SRCS) 
##	g++ -I. -I/usr/include/eigen3/ -I$(USERFS)/include $(OPTS) \
##		-I$(USERFS)/include -L$(USERFS)/lib -luserfuns -o $@ $< $(CPPTOOLS)
	g++ -I. -I/usr/include/eigen3/ $(OPTS) -o $@ $< $(CPPTOOLS)

#w Compile and run
run:
	$(MAKE) prog
	./trybt.bin

#w Show targets
what:
	@makewhat.pl -s Makefile
