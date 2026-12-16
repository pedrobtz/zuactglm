CC = cc
CFLAGS = -O2 -g -Wall -Wextra -pedantic
CPPFLAGS = -I../src/core
LDLIBS = -lm

OBJECTS = test_accumulate.o test_cd.o zag_accumulate.o zag_cd.o

zag_ctest: $(OBJECTS)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $(OBJECTS) $(LDLIBS)

test_accumulate.o: test_accumulate.c ../src/core/zag_accumulate.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

test_cd.o: test_cd.c ../src/core/zag_cd.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

zag_accumulate.o: ../src/core/zag_accumulate.c ../src/core/zag_accumulate.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

zag_cd.o: ../src/core/zag_cd.c ../src/core/zag_cd.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

check: zag_ctest
	./zag_ctest

clean:
	rm -f zag_ctest $(OBJECTS)

.PHONY: check clean
