.PHONY: all bench clean

CC      = gcc
CFLAGS  = -O3 -ffast-math -march=native
SBCL    = sbcl --noinform --no-userinit --no-sysinit
SCHEME   = scheme --program
SCHEME-C  = scheme -q --optimize-level 3

N ?= 50000000

all: nbody-c nbody-lisp nbody.so nbody.class

nbody-c: nbody.c
	$(CC) $(CFLAGS) -o $@ $< -lm

nbody-lisp: nbody.lisp
	$(SBCL) \
		--load "nbody.lisp" \
		--eval '(sb-ext:save-lisp-and-die "nbody-lisp" :toplevel (function main) :purify t :executable t)'

nbody.so: nbody.scm
	echo '(compile-program "nbody.scm")' | $(SCHEME-C)

nbody.class: nbody.java
	javac nbody.java

define median3
	@out1=$$($(1) 2>&1); out2=$$($(1) 2>&1); out3=$$($(1) 2>&1); \
	energy=$$(echo "$$out1" | head -1); \
	t1=$$(echo "$$out1" | sed -n 's/timing: \([0-9]*\) ms/\1/p'); \
	t2=$$(echo "$$out2" | sed -n 's/timing: \([0-9]*\) ms/\1/p'); \
	t3=$$(echo "$$out3" | sed -n 's/timing: \([0-9]*\) ms/\1/p'); \
	median=$$(printf '%s\n' $$t1 $$t2 $$t3 | sort -n | sed -n '2p'); \
	echo "$$energy"; \
	echo "runs: $$t1 $$t2 $$t3 ms"; \
	echo "median: $$median ms"
endef

bench: all
	@echo "=== C (gcc -O3 -ffast-math) ==="
	$(call median3,./nbody-c $(N))
	@echo ""
	@echo "=== Lisp (SBCL) ==="
	$(call median3,./nbody-lisp $(N))
	@echo ""
	@echo "=== Scheme (Chez) ==="
	$(call median3,$(SCHEME) ./nbody.so $(N))
	@echo ""
	@echo "=== Java ==="
	$(call median3,java nbody $(N))

clean:
	rm -f nbody-c nbody-lisp nbody.so *.class
