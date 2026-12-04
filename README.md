# ondes-voice

The sound of the ondes Martenot as a small C++ library: the tube voice of ondes Martenot No. 169 and the tiroir timbres of the Model 7, ready to play from a ribbon, a knob, MIDI or a sequencer.

Header-only C++17 with no dependencies. It runs on a Daisy Seed, in a plugin or on a desktop.

**Listen:** [media/demo.mp3](media/demo.mp3) plays one phrase on each timbre, then O+8, then all five tone timbres together.

## Timbres

| Key | Name | Sound |
|---|---|---|
| O | ondes | The tube voice of ondes No. 169, precomputed from a circuit model of its demodulator, preamplifier and power amplifier |
| 8 | octaviant | Full-wave rectified sine: even harmonics only |
| C | creux | Triangle softly clipped by back-to-back zeners |
| G | gambe | 50 % square |
| N | nasillard | Fixed 100 µs pulse every cycle, which gives a fixed formant |
| S | souffle | White noise |

As on the instrument, the enabled keys are summed, each at the level measured on the Model 7 mixer. Every table is band-limited, so there is no aliasing at any pitch. The output stays within ±0.95 for any combination of keys at any pitch.

## Use

Add `include/` to your include path.

```cpp
#include "ondes/voice.h"

static ondes::Tables tables;   // 15 MB, filled once
ondes::Voice voice;

ondes::Build(tables);          // about a second on a Daisy Seed
voice.T  = &tables;
voice.fs = 48000;

// once per audio block:
voice.Render(out, n, midi_note, intensity, 1u << ondes::kO | 1u << ondes::k8);
```

`Render` glides across the block from the previous pitch and intensity to the new ones, so a ribbon or a slow control rate stays smooth. The arguments:

- `midi_note` is a float, so slides and vibrato are just fractional notes.
- `intensity` runs from 0 to 1, playing the part of the intensity key (touche); it scales the output linearly.
- The mask holds one bit per timbre: `kO`, `k8`, `kC`, `kG`, `kN`, `kS`.

Key changes ramp over 5 ms, so switching makes no clicks. One `Tables` serves any number of voices.

**Memory:** `Tables` needs 15 MB. On a Daisy Seed, declare it `DSY_SDRAM_BSS`.

## Examples

- `make demo` writes `demo.wav` from [examples/render_wav.cpp](examples/render_wav.cpp).
- [examples/daisy](examples/daisy) is a minimal Daisy Seed instrument: a pitch knob, an intensity knob and six timbre switches. Wiring is at the top of `main.cpp`. To build it:
  ```sh
  cd examples/daisy
  git clone --recurse-submodules --branch v8.1.0 https://github.com/electro-smith/libDaisy
  make -C libDaisy && make
  make program-dfu        # Seed in DFU mode: hold BOOT, tap RESET
  ```
  It needs the [Arm GNU toolchain](https://developer.arm.com/downloads/-/arm-gnu-toolchain-downloads).

## The O voice

The O timbre comes from a model of stages 3–5 of ondes Martenot No. 169, after J. Najnudel, T. Hélie, D. Roze and H. Boutin, *Simulation of an Ondes Martenot Circuit*, IEEE TASLP (Table II values):

- Demodulator, preamplifier and power amplifier tubes (6C5, 6C5, 2A3), modelled with Koren triode equations.
- The two heterodyne oscillators, run at about 80 kHz and 80 kHz − f.

[tools/tube_model.cpp](tools/tube_model.cpp) simulates the circuit and stores the steady-state harmonics of each whole tone in `include/ondes/tube_tables.h`; `make tables` regenerates them.

The paper does not give the oscillator amplitude. The model uses 1.1 V, which reproduces the output levels of the paper's Fig. 9b–c. As the circuit predicts, low notes are richer and quieter: C3 is about 9 dB below C6.

The other timbres follow J. Loriod, *Technique de l'onde électronique* (1993), with shapes and mixer levels from the Model 7 boards JB3/JB4 at [ondes.net/schematics](https://ondes.net/schematics/). Two values are estimates read from those schematics: the C clip level (80 %) and the N pulse width.

Not included: the g and T keys, the transposition keys, the filtre/feutré, and the diffuseurs (Principal, Palme, Métallique). The output is the dry signal, before any loudspeaker.

## Tests

`make check` tests the voice against its specifications and against the circuit model:

- Energy off the harmonics stays below −70 dB for every timbre from 32 Hz to 3.7 kHz.
- O between table pitches stays within −30 dB of the circuit simulation at that exact pitch.

The Daisy example compiles against libDaisy v8.1.0 but has not been run on a Seed yet.

## License

GPL-3.0-or-later. See [LICENSE](LICENSE).
