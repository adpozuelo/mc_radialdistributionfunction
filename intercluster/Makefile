CUFC = nvfortran
CUFFLAGS = -shared -O3
CUFFILES = rdfGpuLib.cuf
CUFSOLIB = -o rdfGpuLib.so

FC = gfortran
FFLAGS = -shared -O3 -fPIC
FFILES = intpot.f90
FSOLIB = -o intpot.so

sq : $(CUFFILES)
	$(CUFC) $(CUFFLAGS) $(CUFFILES) $(CUFSOLIB)
	$(FC) $(FFLAGS) $(FFILES) $(FSOLIB)

clean:
	rm -f *.so
	rm -f *.mod
	rm -f *.btr
	rm -f *.pyc
	rm -f *.87
	rm -f *.88
	rm -f *.89

deepclean:
	rm -f *.so
	rm -f *.mod
	rm -f *.btr
	rm -f *.pyc
	rm -f *.87
	rm -f *.88
	rm -f *.89
	rm -f *.dat
	rm -f *.png
	rm -f *.lammpstrj
	rm -f *.profile
	rm -f *.rdf
	rm -f *.ref
	rm -f log.lammps
	rm -rf __pycache__
