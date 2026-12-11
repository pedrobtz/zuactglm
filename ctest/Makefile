CC = cc
CFLAGS = -O2 -g -Wall -Wextra -pedantic
CPPFLAGS = -I../src/core

zag_ctest: test_accumulate.o zag_accumulate.o
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $^

test_accumulate.o: test_accumulate.c ../src/core/zag_accumulate.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

zag_accumulate.o: ../src/core/zag_accumulate.c ../src/core/zag_accumulate.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

check: zag_ctest
	./zag_ctest

clean:
	rm -f zag_ctest test_accumulate.o zag_accumulate.o

.PHONY: check clean
