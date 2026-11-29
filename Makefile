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

ProGenFixer: ProGenFixer.c kthread.c khashl.h ketopt.h kseq.h kthread.h bbf.h
	$(CC) $(CFLAGS) -o $@ ProGenFixer.c kthread.c $(LIBS) -lpthread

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

clean:
	rm -fr *.dSYM $(PROG)
