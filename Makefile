# SSIMC - a compander for SSIM image quality metric
CC      ?= cc
CFLAGS  ?= -std=c89 -pedantic -Wall -Wextra -O3
CPPFLAGS = -Iinclude
LDLIBS   = -lm

all: ssimc

ssimc.o: src/ssimc.c include/ssimc.h
	$(CC) $(CFLAGS) $(CPPFLAGS) -c src/ssimc.c -o ssimc.o

ssimc: src/main.c ssimc.o include/ssimc.h
	$(CC) $(CFLAGS) $(CPPFLAGS) src/main.c ssimc.o -o ssimc $(LDLIBS)

test_ssimc: test/test_ssimc.c ssimc.o include/ssimc.h
	$(CC) $(CFLAGS) $(CPPFLAGS) test/test_ssimc.c ssimc.o -o test_ssimc $(LDLIBS)

test: test_ssimc
	./test_ssimc

docs:
	doxygen Doxyfile

clean:
	rm -f ssimc.o ssimc test_ssimc
	rm -rf docs/html

.PHONY: all test docs clean
