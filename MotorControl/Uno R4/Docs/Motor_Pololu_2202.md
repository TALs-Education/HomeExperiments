# Motor: Pololu 30:1 Micro Metal Gearmotor LP 6V, extended motor shaft

Pololu item **#2202** (the 30:1 version; other stations use other ratios of the same family, see the guide's Appendix B), https://www.pololu.com/product/2202 (specs taken on 2026-12-20).

| Parameter | Value (Pololu, at 6 V) |
|---|---|
| Gear ratio | **29.86 : 1** (nominal "30:1") |
| No-load speed | 450 rpm (47.1 rad/s), ±20 % |
| No-load current | 0.04 A, ±50 % |
| Stall current | 0.36 A (extrapolated) |
| Stall torque | 0.29 kg·cm (28 mN·m) |
| Max output power | 0.31 W |
| Max efficiency | 34 % at 320 rpm, 0.066 kg·cm, 0.11 A |
| Size, weight | 10 × 12 × 25 mm gearbox + motor, 9.5 g |
| Output shaft | 3 mm D shaft |
| Extended motor shaft | 1 mm dia, 4.5 mm long (for the encoder magnet) |
| Brushes | LP = low power, precious-metal brushes |

## Encoder: Pololu magnetic encoder for micro metal gearmotors, 12 CPR
Pololu #4761 (side-entry connector) or #4760 (top-entry): https://www.pololu.com/product/4761
- The encoder gives **12 counts per motor-shaft turn**, counting both edges of both channels. That's 3 pulses per channel, which is `EncoderLines = 3` in 4x mode in the Motor Encoder block.
- At the output shaft that's 12 × 29.86 = **358.3 counts/turn**, or 0.0175 rad (1.0°) per count.
- Supply is 2.7–18 V. On the shield it runs from 5 V, and outputs A/B are 5 V logic.
- Connector pinout: 1 GND, 2 B, 3 A, 4 VCC, 5 motor M2, 6 motor M1.
- Schematic: https://www.pololu.com/file/0J1718/pololu-4760-4761-schematic.pdf

## Files
- `Pololu_MicroMetalGearmotors_Datasheet_rev6.2.pdf`: the family datasheet, with performance graphs for every gear ratio and motor version. From https://www.pololu.com/file/0J1487/pololu-micro-metal-gearmotors-rev-6-2.pdf
- `Pololu_MicroMetalGearmotors_Dimensions.pdf`: the dimension drawings. From https://www.pololu.com/file/0J949/micro-metal-gearmotors-dimensions.pdf
