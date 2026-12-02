MODULE_TOPDIR = $(HOME)/dev/grass

PGM = i.atcorr2

# ── Sources ─────────────────────────────────────────────────────────────────
MOD_OBJS = main.o

# ── Compiler / linker options ────────────────────────────────────────────────
# Uses the system-installed libsixsv (package libsixsv-dev / libsixsv1).
# Headers: /usr/include/sixsv/   Library: /usr/lib/x86_64-linux-gnu/libsixsv.so
EXTRA_INC     = -I/usr/include/sixsv
EXTRA_CFLAGS  = -O3 -ffast-math -fopenmp -std=c11 \
                -Wall -Wextra -Wno-unused-parameter
EXTRA_LDFLAGS = -fopenmp
LIBES         = -lsixsv $(RASTERLIB) $(GISLIB) $(MATHLIB)

include $(MODULE_TOPDIR)/include/Make/Module.make

default: cmd
