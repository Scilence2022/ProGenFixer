CC ?= cc
CFLAGS ?= -g -Wall -O3 -ffast-math
CXXFLAGS ?= $(CFLAGS) -std=c++11
LIBS ?= -lz -lm
PROG = ProGenFixer
PREFIX ?= /usr/local
BINDIR ?= $(PREFIX)/bin

ifneq ($(asan),)
	CFLAGS+=-fsanitize=address
	LIBS+=-fsanitize=address
endif

.PHONY: all clean install uninstall test

all: $(PROG)

HEADERS = khashl.h ketopt.h kseq.h kthread.h bbf.h

# ProGenFixer.c is compiled twice: with 64-bit k-mers (k <= 31, the real
# main) and with 128-bit k-mers (k <= 63, entered through pgf_main_k128).
ProGenFixer: ProGenFixer.c kthread.c progenfixer_k128.o $(HEADERS)
	$(CC) $(CFLAGS) -DPGF_DISPATCH -o $@ ProGenFixer.c progenfixer_k128.o kthread.c $(LIBS) -lpthread

progenfixer_k128.o: ProGenFixer.c $(HEADERS)
	$(CC) $(CFLAGS) -DPGF_KMER_BITS=128 -DPGF_ENTRY=pgf_main_k128 -c -o $@ ProGenFixer.c

install: $(PROG)
	install -d "$(DESTDIR)$(BINDIR)"
	install -m 755 "$(PROG)" "$(DESTDIR)$(BINDIR)/$(PROG)"

uninstall:
	rm -f "$(DESTDIR)$(BINDIR)/$(PROG)"

test: $(PROG)
	bash tests/test_apply_variations.sh
	bash tests/test_backfill_vcf_emit.sh
	bash tests/test_min_cov_region_detection.sh
	bash tests/test_example_dataset.sh
	bash tests/test_repeat_resolution.sh
	bash tests/test_bloom_filter.sh
	bash tests/test_large_k.sh

clean:
	rm -fr *.dSYM *.o $(PROG)
