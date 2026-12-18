FC := gfortran
FFLAGS ?= -O2 -std=legacy
LDFLAGS ?= -static

SRC := PB3D.CORE.for

ifeq ($(OS),Windows_NT)
TARGET := PB3D.CORE.exe
else
TARGET := PB3D.CORE
endif

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(SRC)
	$(FC) $(FFLAGS) $< -o $@ $(LDFLAGS)

clean:
	$(RM) PB3D.CORE PB3D.CORE.exe *.mod *.o
