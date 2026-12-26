# TUBE EQ 1A

![The TUBE EQ 1A panel on the MPC's screen](docs/screenshot.png)

A passive program equalizer with a tube make-up stage for Akai MPC standalone, by lolfireball. It is a modified version of
[ASP Pullteq P-A1](https://github.com/cloudsp-audio/asp-pullteq-pa1) 1.1.0 by **ClouDSP**: the same circuit model, cut down
to the controls of the pure unit, made much lighter for the MPC's processor, with a new panel.

## Controls

| Control | What it does |
|---|---|
| Low Boost, Low Atten | 0 to 10, both at Low Frequency (20, 30, 60, 100 Hz). Turn up both at once for the known trick: more deep bass with a dip above it |
| High Boost | 0 to 10, a bell at High Frequency (3, 4, 5, 8, 10, 12, 16 kHz) |
| Bandwidth | Width of the high boost, 0 sharp to 10 broad |
| High Atten | 0 to 10, cuts above Atten Sel (5, 10, 20 kHz) |
| EQ In | Out takes the filters out. The tubes and transformers stay in the path, as on the original |

There is no level knob, as on the original. **A big boost gets loud: turn the track down.** The left and right sides are
worked out on their own, with the same settings. The model always runs at twice the sample rate.

**Q-Links.** First bank: Low Boost, Low Atten, Low Frequency, EQ In. Second bank: High Boost, Bandwidth, High Frequency,
High Atten. Third bank: Atten Sel. On the MPC Sample the knobs are Low Boost, Low Atten and High Boost, with SHIFT Low
Frequency, High Frequency and High Atten.

## What is different from ASP Pullteq P-A1

**New**

- Runs on a standalone MPC instead of in a DAW, with touch screen, Q-Links and MPC preset files.
- A new panel.

**Left out**, because the software added them

- Trims, mix, bypass, and the other oversampling settings (always 2x).
- 2 of the factory presets, because they need an input trim or a mix.

The other 47 presets are ClouDSP's, with the same tone. Most of the originals also set the level with an output trim,
which this version does not have: 35 are louder here, by up to 13 dB (Bass Dub Dark), and 8 are quieter, by up to 5 dB
(Hat Thin Bright).

**Changed in the code.** Every equation and constant that is left is the original's, and the circuit is still worked out
in double precision. Changed files say so in their first line; notes marked `lolfireball` in the source explain the rest.

- Taken out: mono, the second set of coil values, the straight amplifier, other oversampling settings.
- `SteadyNetwork` (new): while no control moves, the passive network is one fixed linear system. It is worked out in the
  coordinates where its six states hardly touch each other. While a control moves, ClouDSP's own form runs.
- `TubeFeedbackAmp`, `AmpTables.h`: tables choose where the solver starts, so one exact step reaches ClouDSP's own
  tolerance. What does not pass goes on until it does.
- `AudioTaper.h`: the same curves, multiplied out when the plugin is compiled.
- `FrameHalfband.h`, `FloatQuad.h`, `DoublePair.h`: both sides at once with ARM vector instructions.
- A track that has gone silent, and has rung out, is skipped.

**The sound,** compared with ClouDSP's code at the same settings:

| | Largest difference, relative to the signal |
|---|---|
| All presets at 44.1, 48 and 96 kHz | -131 dB |
| Random settings, levels, block sizes and automation | -119 dB |
| Extreme dials with nothing but a 20 to 60 Hz tone | -110 dB |

What is left is the rounding of the oversampling filters, which work in single precision as in the original.

**CPU,** estimated for the MPC's kind of processor, one instance at 44.1 kHz: from about 12 % of a Cortex-A55 core at
1.8 GHz to about 0.5 %. On the ARM64 computer it was built on, it takes 10 times less than before.

**Tested** with the SDK's host simulator and by lolfireball on an MPC Live III, where everything worked. CPU use has not been
measured on an MPC.

## Install

Standalone MPC with MPC OS 3.10.1 or later:

1. Build it (below), or take `tube-eq-1a-0.1.1-mpc.zip` from the [Releases page](https://github.com/lolfireball/tube-eq-1a/releases).
2. Copy the folder `lolfireball - VST - TUBE EQ 1A` into a folder named `VST2 Plugins` at the top level of a USB drive, an
   SD card or the internal drive.
3. On the MPC, open Preferences > Enhancements (Beta) and switch on Enable Enhancements and External Plugin Support.
4. The plugin is under External Plugins, as an insert effect.

After an update that changes the panel, replace the whole folder and restart the MPC. It also runs on an MPC Sample
(firmware 1.4.0 or later) as a Knob FX.

inMusic and Akai do not support third-party plugins. Save your work often.

## Build

You need Python 3.9 or later, Git, and the [MPC Plugin Builder SDK](https://github.com/inmusic-software/mpc-plugin-builder-sdk) (made with version 1.2), which fetches its
own compiler:

```
git clone https://github.com/inmusic-software/mpc-plugin-builder-sdk.git
cd mpc-plugin-builder-sdk
git apply ../tube-eq-1a/sdk-patch/knobs-follow-presets.patch
cd ../tube-eq-1a
MPC_SDK=../mpc-plugin-builder-sdk python3 build.py
python3 ../mpc-plugin-builder-sdk/tools/package.py .
```

The plugin folder is then in `build/` and a zip in `dist/`. Use this project's `build.py`, not the SDK's: the model needs C++20 and its own rounding setting.

`sdk-patch/knobs-follow-presets.patch` is a small change to the SDK's framework. Without it the sound follows a loaded
preset, but the knobs on the screen stay where they were.

## Credits

- **ClouDSP** made [ASP Pullteq P-A1](https://github.com/cloudsp-audio/asp-pullteq-pa1): the circuit model, the oversampling and the
  factory presets. The history of that project also names **.prodbt ABR**, for its README. This port starts from commit
  `af6169b5684cf26e5c9c13ef07f552416545f62a`, with [asp-framework](https://github.com/cloudsp-audio/asp-framework) at `c5c6e383ff075948556dbbfc0be988afbba89248`.
- **Laurent de Soras** wrote [HIIR](http://ldesoras.free.fr/prod.html), the oversampling filters.
- **inMusic** made the [MPC Plugin Builder SDK](https://github.com/inmusic-software/mpc-plugin-builder-sdk).
- **lolfireball**: the MPC version, the changes listed above, and the panel design.

Thank you to all of them. If you like the sound, look at the original: it has more controls and runs in a DAW as VST3
and CLAP.

## Licence

GNU Affero General Public License 3.0, see [LICENSE](LICENSE), like ASP Pullteq P-A1 itself. If you pass this plugin on, changed or
not, pass its source on too. Other people's code and its licences are in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

This is an independent project. It is not made, sponsored or endorsed by the authors of ASP Pullteq P-A1, by inMusic or Akai, or by
any maker of the original hardware. "MPC" and "Akai Professional" are trademarks of inMusic Brands, Inc. "VST" is a
trademark of Steinberg Media Technologies GmbH.
