# List object names here

OBJS=basis.o common.o linalg.o linalg_$(LATYPE).o mo.o

all: molsph2cart inp2hippo

molsph2cart: molsph2cart.f90 prereq
	$(F90) $(FFLAGS) $(LINALG_FLAGS) $(OBJS) $< -o ../molsph2cart

inp2hippo: inp2hippo.f90 prereq
	$(F90) $(FFLAGS) $(LINALG_FLAGS) $(OBJS) $< -o ../inp2hippo

prereq: $(OBJS)

basis.o: basis.f90 common.o linalg.o linalg_$(LATYPE).o
	$(F90) -c $(FFLAGS) $<

common.o: common.f90
	$(F90) -c $(FFLAGS) $<

linalg_$(LATYPE).o:  linalg_$(LATYPE).f90 linalg.o common.o
	$(F90) -c $(FFLAGS) $<

linalg.o: linalg.f90 common.o
	$(F90) -c $(FFLAGS) $<

mo.o: mo.f90 common.o linalg.o basis.o
	$(F90) -c $(FFLAGS) $<

clean:
	rm -f *.o *.mod *.smod ../molsph2cart ../inp2hippo
