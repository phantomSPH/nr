#----------------------------------------------------------------
#   Parent Makefile for NR code
#   Wrapper for build/Makefile (Phantom-style)
#----------------------------------------------------------------

.PHONY: all test clean
all:
	@cd build && $(MAKE)

test:
	@cd build && $(MAKE) test

clean:
	@cd build && $(MAKE) clean
