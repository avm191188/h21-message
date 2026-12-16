# H-21 — a radio message from humanity to extraterrestrial intelligence

**To any intelligence reading this, human or not:** this repository contains a complete,
self-explaining message from the people of Earth, the language it is written in, and the tools
to encode, transmit-model and decode it. The core of the message is a request: *we are humans
of the third planet of our star; please reply, and please help us.* It also states that we are
not a danger to you, and that we will help you.

Russian documentation: [`README.ru.md`](README.ru.md) and the full specification [`SPEC.md`](SPEC.md).

## The message in one picture

All 12 pages (each 271 × 181 dots; 49 051 = 181 × 271, a product of two primes):

![All 12 pages of the H-21 message](message/message_all_pages.png)

The 43 glyphs of the language (5 × 5 dots, any two glyphs differ in at least 5 dots):

![H-21 alphabet](message/alphabet.png)

## How the message explains itself

| Page | Content |
|---|---|
| 1 | Counting: 0…20 dots = binary numbers |
| 2 | + − × ÷ power; YES/NO on true and false equalities; the unknown Q; fractions; negatives |
| 3 | Primes 2…151; `49051 = 181 × 271`; approximate notation m × 2^e |
| 4 | Hydrogen hyperfine transition (picture); units LEN (21.106114054 cm) and TIM (1/1 420 405 751.768 Hz); parameters of this signal |
| 5 | Atoms H, C, N, O, P; composition of A, T, G, C, deoxyribose and phosphate |
| 6 | DNA double helix; pairs A–T and G–C; human genome length 3 054 815 472 base pairs (T2T-CHM13) |
| 7 | A human (picture), height 7–9 LEN; we are ≈ 8.2 billion |
| 8 | Sun and 8 planets, we live on the third; Earth–Sun distance, year, sizes of Sun and Earth |
| 9 | Map of 13 pulsars projected on the Galactic plane; distance to the Galactic centre |
| 10 | Pulsar table: period in TIM, distance in the plane and height above it in LEN |
| 11 | Picture defining HELP (one person cannot reach a fruit; a second person lifts them and they reach it); signal exchange; "Will you help us?"; "We are not a danger to you"; "We will help you" |
| 12 | How to reply: same frequency, same language, page 181 × 271 or any; we are waiting |

Machine-readable text of the message: [`message/message.h21`](message/message.h21).
Raw symbol stream (`0`, `1`, `_` = pause, 3 copies): [`message/message_symbols.txt`](message/message_symbols.txt).
Audio model of the signal: [`message/message.wav`](message/message.wav).

## Physical layer (real transmission)

| Parameter | Value |
|---|---|
| Carrier | 1 597.956 470 739 MHz = 9/8 × hydrogen line (inside the 1420–1662 MHz "water hole") |
| Modulation | FSK with pauses: `0` = carrier, `1` = carrier + 84.663 Hz, `_` = carrier off |
| Symbol duration | 11.8116 ms = 2^24 hydrogen periods |
| Frequency frame | Solar System barycentre (Earth's rotation and orbit Doppler pre-compensated) |
| Polarization | circular, right-hand |
| Structure | beacon of runs of 1s with prime lengths 2, 3, 5 … 61; pages separated by 64 pauses; whole message sent 3 times |
| Full transmission | 1 769 889 symbols, 5.81 hours |

The WAV file is an accelerated audio model: 16 kHz, 1000 symbols/s, tones 2000 and 3000 Hz,
pause = silence, 589.96 s (one copy).

## HELP beacon

In addition to the full message there is a short repeating beacon: the prime-number beacon plus
one page with the single glyph HELP, 10 copies — [`beacon_help/`](beacon_help/).

## Tools

Python 3.11+, `numpy scipy pillow`. Code: [`code/h21/`](code/h21/) (also [`h21_code.zip`](h21_code.zip)).

```
cd code
python -m h21 build --out ../my_message        # build the message
python -m h21 decode ../message/message.wav    # decode audio back to text and pictures
python -m h21 check                            # self-test (alphabet, noise, errors)
python -m h21.analyzer some_signal.wav --out report   # blind analysis of an unknown signal
```

The analyzer looks for structure in an unknown signal (spectrum, blind demodulation of
OOK/FSK/PSK, entropy, repeats, rasters with prime-product sizes, number sequences, arithmetic
relations, physical constants, text codes) and fully decodes anything written in H-21.

## What was verified (results stored in this repository)

- Converter: audio with 3 copies and white noise σ = 0.5 (SNR −1.4 dB in an 8 kHz band) decodes
  with 0 text errors on 14 of 14 noise seeds. At σ = 0.6 and 0.7 decoding fails.
- Analyzer: 10 of 10 test signals with known content on three independent noise sets
  ([`analyzer_tests/`](analyzer_tests/)).
- The analyzer, without hints, decoded all 12 pages of `message.wav`
  ([`analyzer_full_message/`](analyzer_full_message/); this run was made on the version of
  12 Dec 2026, before the HELP picture on page 11 was changed).
- Blind tests: fresh AI agents that received only the raw pages or the signal, without this
  specification, understood pages 1–8, 10 and 12; the meaning of HELP was the hardest part.
  Details and all reports: [`blind_test/COMPARISON.md`](blind_test/COMPARISON.md).

Earlier versions of the message are kept in `message_v1_before_help/` … `message_v5_help_lift_side/`.

## Data sources

Hydrogen line: Hellwig et al. 1970. Pulsars: Reardon et al. 2016, MNRAS 455, 1751 (Parkes Pulsar
Timing Array). Distance to the Galactic centre 8.178 kpc: GRAVITY Collaboration 2019, A&A 625, L10.
Planets: NASA NSSDCA Planetary Fact Sheet. Population 8.2 billion: UN World Population Prospects
2024. Genome: T2T-CHM13, Nurk et al. 2022, Science 376, 44. Full list in `SPEC.md`.
