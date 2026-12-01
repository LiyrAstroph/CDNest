SHELL=/bin/bash

# if CC is the default value (cc), then CC=mpicc
ifeq (${CC}, cc)
  $(info use mpicc)
  CC       = mpicc
endif
$(info  CC = $(CC))

OPTIMIZE = -O3 -march=native -mtune=native -Wall -finline-functions -fcommon -std=c11
#OPTIMIZE += -DDebug

#---------target system
#SYSTEM="Darwin"
SYSTEM="Linux"
#SYSTEM="Cluster"
#SYSTEM="TianheII"


ifeq ($(SYSTEM), "Linux")
NCORE      :=$(grep -c ^processor /proc/cpuinfo)
# GSL_INCL    = $(shell pkg-config --cflags gsl) 
# GSL_LIBS    = $(shell pkg-config --libs gsl) 

HWLOC_INCL  = 
HWLOC_LIBS  = 

OPTIMIZE    += 
endif

ifeq ($(SYSTEM), "Darwin")
NCORE      := $(shell sysctl machdep.cpu.core_count | awk '{print $2}')
# GSL_INCL    = $(shell pkg-config --cflags gsl) 
# GSL_LIBS    = $(shell pkg-config --libs gsl)   

HWLOC_INCL  = $(shell pkg-config --cflags hwloc) 
HWLOC_LIBS  = $(shell pkg-config --libs hwloc)  

OPTIMIZE    += 
endif

ifeq ($(SYSTEM), "Cluster")
# GSL_INCL = -I/sharefs/mbh/user/liyanrong/soft/gsl/include
# GSL_LIBS = -L/sharefs/mbh/user/liyanrong/soft/gsl/lib  -lgsl -lgslcblas -lm
MPICHLIB = -L/sharefs/mbh/user/liyanrong/soft/mpich3/lib -lmpich
MPIINCL  = -I/sharefs/mbh/user/liyanrong/soft/mpich3/include
endif

ifeq ($(SYSTEM), "TianheII")
# GSL_INCL =
# GSL_LIBS = -lgsl -lgslcblas -lm
MPICHLIB = -lmpich
MPIINCL  =
endif

EXEC     = tests/dnest
LDN     = libdnest.so

.PHONY: all
all: $(EXEC) $(LDN)

OPTIONS  = $(OPTIMIZE)
CFLAGS   = $(OPTIONS) $(GSL_INCL) $(LAPACK_INCL) $(CBLAS_INCL) $(MPIINCL) $(HWLOC_INCL)
LIBS     = $(GSL_LIBS) $(LAPACK_LIBS) $(CBLAS_LIBS) $(MPICHLIB) $(HWLOC_LIBS) -lm


SRC      = src/
INCL     = Makefile $(SRC)/dnestvars.h $(SRC)/model1.h $(SRC)/model2.h $(SRC)/model3.h \
           $(SRC)/dnest.h $(SRC)/mygetopt.h $(SRC)/gsl_errno.h $(SRC)/gsl_rng.h        \
		   $(SRC)/progress-bar.h
 
OBJS = $(SRC)/dnest.o $(SRC)/dnestvars.o $(SRC)/dnestpostprocess.o $(SRC)/model1.o \
       $(SRC)/main.o $(SRC)/model2.o $(SRC)/model3.o $(SRC)/mygetopt.o             \
	   $(SRC)/gsl_errno.o $(SRC)/gsl_rng.o  $(SRC)/progress-bar.o

$(EXEC): $(OBJS)
	cd $(SRC)
	$(CC) $(OPTIMIZE) $(CFLAGS) $(OBJS) $(LIBS) -o $@
	
$(LDN): $(OBJS)
	$(CC) $(OPTIMIZE) $(CFLAGS) $(LIBS) -fPIC -shared -o libdnest.so $(SRC)/dnest.c      \
	$(SRC)/dnestvars.c $(SRC)/dnestpostprocess.c $(SRC)/progress-bar.c $(SRC)/mygetopt.c \
	$(SRC)/gsl_rng.c  $(SRC)/gsl_errno.c
	#ar rcs libdnest.a dnest.o dnestvars.o 
	cp $(SRC)/dnest.h .

$(OBJS): $(INCL)

clean:
	rm $(SRC)/*.o $(EXEC) libdnest.so *.h
