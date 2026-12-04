# Desktop builds. The Daisy example has its own Makefile in examples/daisy/.
CXX ?= c++
FLAGS = -std=c++17 -O2 -Iinclude

check: build/tube_model
	build/tube_model check
tables: build/tube_model
	build/tube_model gen
demo: build/render_wav
	build/render_wav

build/tube_model: tools/tube_model.cpp include/ondes/voice.h include/ondes/tube_tables.h
	@mkdir -p build
	$(CXX) $(FLAGS) -o $@ $<
build/render_wav: examples/render_wav.cpp include/ondes/voice.h include/ondes/tube_tables.h
	@mkdir -p build
	$(CXX) $(FLAGS) -o $@ $<

.PHONY: check tables demo
