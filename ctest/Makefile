CC = cc
CFLAGS = -O2 -g -Wall -Wextra -pedantic
# ZAG_GUARD: canary cells between the workspace's regions, checked by the
# driver after every accumulation (#119); the package builds with none.
CPPFLAGS = -I../src/core -DZAG_GUARD=8
LDLIBS = -lm

OBJECTS = test_accumulate.o test_cd.o zag_accumulate.o zag_cd.o
SOURCES = test_accumulate.c test_cd.c ../src/core/zag_accumulate.c ../src/core/zag_cd.c

# The variants below build the driver in one command each, apart from the
# objects: the plain build keeps one -c per file, which Mull needs.
SANFLAGS = -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined \
	-fno-sanitize-recover=undefined
OMPFLAGS = -fopenmp
OMPLIBS =
VALGRIND = valgrind --error-exitcode=1 --track-origins=yes --leak-check=full \
	--errors-for-leak-kinds=definite

zag_ctest: $(OBJECTS)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $(OBJECTS) $(LDLIBS)

test_accumulate.o: test_accumulate.c ../src/core/zag_accumulate.h ../src/core/zag_hessian.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

test_cd.o: test_cd.c ../src/core/zag_cd.h ../src/core/zag_hessian.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

zag_accumulate.o: ../src/core/zag_accumulate.c ../src/core/zag_accumulate.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

zag_cd.o: ../src/core/zag_cd.c ../src/core/zag_cd.h ../src/core/zag_hessian.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

check: zag_ctest
	./zag_ctest

# AddressSanitizer and UBSan: a read or write one past a term's column, the
# term list or a 1024-row stack buffer of zag_eta() (#119).
asan:
	$(CC) $(CPPFLAGS) $(SANFLAGS) -o zag_ctest_asan $(SOURCES) $(LDLIBS)
	./zag_ctest_asan

# OpenMP: the blocks summed on 2 to 8 threads at once, bit-identical to one
# thread, so per-thread scratch that overlaps shows (#119).
omp:
	$(CC) $(CPPFLAGS) $(CFLAGS) $(OMPFLAGS) -o zag_ctest_omp $(SOURCES) $(OMPLIBS) $(LDLIBS)
	./zag_ctest_omp --openmp

# Memcheck on the plain build: a read of a stack cell never written.
valgrind: zag_ctest
	$(VALGRIND) ./zag_ctest

clean:
	rm -f zag_ctest zag_ctest_asan zag_ctest_omp $(OBJECTS)
	rm -rf *.dSYM

.PHONY: check asan omp valgrind clean
