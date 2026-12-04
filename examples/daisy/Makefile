# `make`, then hold BOOT, tap RESET, and `make program-dfu`. Needs libDaisy (see README.md).
TARGET = ondes_daisy
CPP_SOURCES = main.cpp
CPP_STANDARD = -std=gnu++17
C_INCLUDES += -I../../include
LIBDAISY_DIR ?= libDaisy
SYSTEM_FILES_DIR = $(LIBDAISY_DIR)/core
include $(SYSTEM_FILES_DIR)/Makefile
