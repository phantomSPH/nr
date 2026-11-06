#----------------------------------------------------------------
#   Parent Makefile for NR code
#   Wrapper for build/Makefile (Phantom-style)
#----------------------------------------------------------------

.PHONY: all lib test clean codegen check-codegen
all:
	@cd build && $(MAKE)

lib:
	@cd build && $(MAKE) lib

test:
	@cd build && $(MAKE) test

codegen:
	@cd build && $(MAKE) codegen

check-codegen:
	@cd build && $(MAKE) check-codegen

clean:
	@cd build && $(MAKE) clean
