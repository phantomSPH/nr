#----------------------------------------------------------------
#   Parent Makefile for NR code
#   Wrapper for build/Makefile (Phantom-style)
#----------------------------------------------------------------

.PHONY: all test clean codegen check-codegen
all:
	@cd build && $(MAKE)

test:
	@cd build && $(MAKE) test

codegen:
	@cd build && $(MAKE) codegen

check-codegen:
	@cd build && $(MAKE) check-codegen

clean:
	@cd build && $(MAKE) clean
