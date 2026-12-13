# makefile for Swiss Ephemeris 3: library libswe.so, programs swetest, swemini, swevents and swectx
#note, -DTLSOFF defines TLS as ''. This makes static data such as swed visible in gdb.
CFLAGS = -g -Wall -fPIC -Wunused-but-set-variable # -DHAVE_FMEMOPEN=0

OP=$(CFLAGS)
SWEVERSION=3.01.00

# directory with the binary ephemeris files sepl_18.se3 and sepl_12.se3,
# needed only by target 'sepl'
EPHE_DIR = /home/ephe

SWEOBJ = swecl.o sweph.o swephlib.o swejpl.o swemmoon.o swemplan.o swedate.o swehouse.o swehel.o sepl_18.o sepl_12.o

.c.o :
	cc $(OP) -c $<

swetest: swetest.o $(SWEOBJ)
	cc $(OP) -o swetest swetest.o $(SWEOBJ) -lm -ldl

swemini: swemini.o $(SWEOBJ)
	cc $(OP) -o swemini swemini.o $(SWEOBJ) -lm -ldl

swevents: swevents.o $(SWEOBJ)
	cc $(OP) -o swevents swevents.o $(SWEOBJ) -lm -ldl

swectx: swectx.o $(SWEOBJ)
	cc $(OP) -o swectx swectx.o $(SWEOBJ) -lm -ldl

# make a local library libswe.so
libswe: $(SWEOBJ)
	cc -shared -Wl,-soname,libswe.so.1 -o libswe.so.$(SWEVERSION) $(SWEOBJ) -lm

# static library libswe.a, used by setest
libswe.a: $(SWEOBJ)
	ar r libswe.a $(SWEOBJ)

# test suite in directory setest (see setest/setest.md):
# 'make test.exp' writes new expected values setest/t.exp, 'make test' runs the tests.
# setest is relinked every time, so that it always uses the current libswe.a.
# A part of the tests: make test S=12  or  make test S=1,5-7,6.3  (setest option -s)
test: libswe.a
	cd setest && rm -f setest && $(MAKE) setest && ./setest $(if $(S),-s $(S)) t

test.exp: libswe.a
	cd setest && rm -f setest && $(MAKE) setest && ./setest -g t

# generate built-in ephemeris files sepl_18.o etc.
sepl:
	./bin2c.pl	$(EPHE_DIR)/sepl_18.se3 sepl_18.c
	./bin2c.pl	$(EPHE_DIR)/sepl_12.se3 sepl_12.c
	gcc  -c sepl_18.c
	gcc  -c sepl_12.c

clean:
	rm -f *.o

###
swecl.o: swejpl.h sweodef.h swephexp.h swedll.h sweph.h swephlib.h
swedate.o: swephexp.h sweodef.h swedll.h sweph.h
swehel.o: swephexp.h sweodef.h swedll.h sweph.h swephlib.h
swehouse.o: swephexp.h sweodef.h swedll.h sweph.h swephlib.h swehouse.h
swejpl.o: swephexp.h sweodef.h swedll.h sweph.h swejpl.h
swemini.o: swephexp.h sweodef.h swedll.h
swectx.o: swephexp.h sweodef.h swedll.h
swemmoon.o: swephexp.h sweodef.h swedll.h sweph.h swephlib.h
swemplan.o: swephexp.h sweodef.h swedll.h sweph.h swephlib.h
sweph.o: swejpl.h sweodef.h swephexp.h swedll.h sweph.h swephlib.h
swephlib.o: swephexp.h sweodef.h swedll.h sweph.h swephlib.h swenut2000a.h
swetest.o: swephexp.h sweodef.h swedll.h sweph.h swephlib.h
swevents.o: swephexp.h sweodef.h swedll.h sweph.h swephlib.h swevents.h
