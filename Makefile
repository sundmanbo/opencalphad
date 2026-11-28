#
# Makefile for OC7 on Linux (made from Makefile_MacOS 2026-11-14)
# Give the command:  make
# This compiles OC and installs the online help in OCHOME (see below)
#
OBJS=getkey.o M_getkey.o ftinyopen.o tinyopen.o tinyfiledialogs.o metlib4.o oclablas.o ocnum.o minpack1.o  gtp3.o matsmin.o smp2.o ocparam.o pmon7.o
LIBS=liboctq.o liboctqisoc.o liboctqcpp.o
EXE=oc7P

#
# IMPORTANT check at the getkey.o: label
#
#	echo "Do not forget to uncomment a line for your OS"
#
#=============================================================================#
# original provided by Matthias Strathmann including OC examples
# NOTE getkey.o : you have to select which getkey routine to compile
#=============================================================================#

FC=gfortran
#=============================================================================#
# For MacOS
#C=cc
#=============================================================================#
# For Linux and other Unix dialects
C=gcc
#=============================================================================#
CPP=g++
# original
# FCOPT= -O2 -fopenmp -fPIC -finit-local-zero
# added -finit-local-zero as STEP1 macro fails 2nd run ... it still fails
# FCOPT= -O2 -fopenmp -fPIC -finit-local-zero
#  -fPIC means position independent code.  Seems needed on some computers
FCOPT= -O2 -fopenmp -fPIC -finit-local-zero

# step1B fails run twice in a row persists even with only option -O0
#FCOPT= -O0 -finit-local-zero
# for debugging
#FCOPT= -fbounds-check -finit-local-zero
# no parallel
#FCOPT= -O2
#FC=ifort
#FCOPT= -check bounds -zero

#=============================================================================#

#Available compilation flags: all, compile, help, OCASI, clean

.PHONY : all OCASI clean

#Compiles OpenCalphad to use as standalone Thermodynamic Equilibrium Calculation
#software.
# ************************************
# OC now requires GNUPLOT 5.2 or later
# ************************************

# To have the command line editing and history feature on your OS 
# you must uncomment the appropriate line after the header getkey.o:

# "all" (the default) compiles OC and installs the online help in OCHOME.
# To only compile, without copying the help files to OCHOME, give the command:
#     make compile
.PHONY: compile
all: compile help
compile: $(OBJS) $(EXE)

# Install the online help (the command ?? in OC): copy the help files to the
# directory OCHOME.  That is the OCHOME environment variable if you have one,
# otherwise a directory OCHOME in your home directory, which OC finds by itself.
# You can also do only this step with the command:  make help
OCHOMEDIR = $(if $(OCHOME),$(OCHOME),$(HOME)/OCHOME)
.PHONY: help
# A file is copied only if it is missing in OCHOME or newer in Docs/Userguide
HELPFILES = Docs/Userguide/ochelp7.html Docs/Userguide/ochelp7.css \
	$(wildcard Docs/Userguide/ochelp7*x.png) $(wildcard Docs/Userguide/*.jpg) Docs/Userguide/ochelp7.pdf Docs/changes.txt
help:
	@mkdir -p "$(OCHOMEDIR)"
	@for f in $(HELPFILES); do \
	  g="$(OCHOMEDIR)/`basename $$f`"; \
	  if [ -f "$$f" ] && { [ ! -f "$$g" ] || [ "$$f" -nt "$$g" ]; }; then \
	    cp -p "$$f" "$(OCHOMEDIR)" && echo "Online help: copied $$f to $(OCHOMEDIR)"; \
	  fi; \
	done


#Compiles the OCASI interfaces of OpenCalphad, so third party software can
#interact with OpenCalphad. Interfaces are provided in C++ and Fortran.
OCASI:
	make $(OBJS) $(LIBS)
	ar sq liboctq-f90.a liboctq.o $(OBJS)
	ar sq liboctq-isoc.a liboctqisoc.o liboctq.o $(OBJS)
	ar sq liboctqcpp.a liboctqcpp.o liboctqisoc.o liboctq.o $(OBJS)
	$(CPP) -shared liboctqcpp.o liboctqisoc.o liboctq.o $(OBJS) -o $(EXE)_OCASI.so -lgfortran

clean:
	rm -r *.mod *.a libs/*.a $(LIBS) $(OBJS) linkoc $(EXE)_OCASI.so $(EXE) 
	
#==============================================================================#

# To have the command line editing and history feature on your OS
# you must uncomment the appropriate line after the header getkey.o:

getkey.o:
	echo "The line below for Linux is used"
	# compile utilities/GETKEY for command line editing
	# Mac >>
	#$(C) -c  -DBSD src/utilities/GETKEY/getkey.c
	# Linux >>
	# echo "In some cases termios.h should be user rather than termio.h"
	$(C) -c  -DLinux src/utilities/GETKEY/getkey.c
	# other UNIX systems >>
	#$(C) -c  -DG77 src/utilities/GETKEY/getkey.c
	# CYGWIN >> 
	#$(C) -c  -DCYGWIN src/utilities/GETKEY/getkey.c

M_getkey.o:
	$(FC) -c $(FCOPT) src/utilities/GETKEY/M_getkey.F90

tinyfiledialogs.o:
	$(C)  -c  src/utilities/TINYFILEDIALOGS/tinyfiledialogs.c

tinyopen.o:
	$(C)  -c  src/utilities/TINYFILEDIALOGS/tinyopen.c

ftinyopen.o:
	$(FC) -c $(FCOPT) src/utilities/TINYFILEDIALOGS/ftinyopen.F90

metlib4.o:	src/utilities/metlib4.F90
	$(FC) -c $(FCOPT) src/models/ocparam.F90
	# lixed for command line editing, tinyfd for open files
	# lixhlp for browser help on Linux and MacOS
	$(FC) -c $(FCOPT) -Dlixed -Dtinyfd -Dlixhlp src/utilities/metlib4.F90

oclablas.o:	src/numlib/oclablas.F90
	$(FC) -c $(FCOPT) src/numlib/oclablas.F90

ocnum.o:	src/numlib/ocnum.F90
	$(FC) -c $(FCOPT) -DNOLAPACK src/numlib/ocnum.F90

minpack1.o:      src/numlib/minpack1.F90
	$(FC) -c $(FCOPT) src/numlib/minpack1.F90

gtp3.o:	src/models/gtp3.F90
	$(FC) -c $(FCOPT) src/models/gtp3.F90

matsmin.o:	src/minimizer/matsmin.F90
	$(FC) -c $(FCOPT) src/minimizer/matsmin.F90

smp2.o:		src/stepmapplot/smp2.F90
	# Remove -Dnotwin if compiled on Windows (for spawning)
	$(FC) -c $(FCOPT) -Dnotwin src/stepmapplot/smp2.F90

pmon7.o:	src/userif/pmon7.F90
	# default wxt graphical driver
	# use -Dqtplt for Qt or (also smaller window)
	# use -Daqplt for aqua plot drivers (also smaller window)
	# use -Dlixhlp for online help in Linux
	# use -Dmachlp for online help in MacOS (browser)
	# use -Dx11 for X11 plot drivers, default on Linux
	# -DOCHOMEDIR tells OC where the help files were installed (OCHOME)
	$(FC) -c $(FCOPT) -Dx11 -Dlixhlp -ffree-line-length-none -DOCHOMEDIR="'$(OCHOMEDIR)'" src/userif/pmon7.F90

liboctq.o:	./examples/TQ4lib/Cpp/liboctq.F90
	$(FC) -c -g $(FCOPT) ./examples/TQ4lib/Cpp/liboctq.F90

liboctqisoc.o:	./examples/TQ4lib/Cpp/Matthias/liboctqisoc.F90
	$(FC) -c -g $(FCOPT) ./examples/TQ4lib/Cpp/Matthias/liboctqisoc.F90

liboctqcpp.o:	./examples/TQ4lib/Cpp/Matthias/liboctqcpp.cpp
	$(CPP) -c -g $(FCOPT) ./examples/TQ4lib/Cpp/Matthias/liboctqcpp.cpp

$(EXE): 
	# Add date of linking to main program
	cp src/pmain1.F90 src/pmain1-save.F90
	$(FC) -o linkoc src/linkocdate.F90
	./linkoc
	rm src/pmain1-save.F90
	# create library liboceq.a
	mkdir -p libs
	ar sq libs/liboceq.a metlib4.o oclablas.o ocnum.o gtp3.o matsmin.o minpack1.o

	# If getkey.o is undefined below
	# you have forgotten to uncomment a line above at getkey.o !!
	$(FC) -o $(EXE) $(FCOPT) src/pmain1.F90 $(OBJS) libs/liboceq.a
	
