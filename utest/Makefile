# Makefile of the unit tests (Claude, 13-dec-2026); called by make utest and
# make utest.exp in the main directory
CFLAGS = -g -Wall -I..
OBJ = utest.o ut_swephlib.o ut_swehouse.o ut_swecl.o ut_fixstar.o ut_files.o ut_calc.o ut_hel.o

utest: $(OBJ) ../libswe.a
	$(CC) $(CFLAGS) -o utest $(OBJ) ../libswe.a -lm -ldl -lpthread

$(OBJ): utest.h ../swephexp.h ../sweph.h ../swephlib.h ../swehouse.h

clean:
	rm -f utest *.o out.txt
