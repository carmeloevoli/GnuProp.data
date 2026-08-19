# Binary table format, version 1.0

All integers and IEEE-754 binary64 values are little-endian. Strings are UTF-8
byte sequences prefixed by an unsigned 32-bit byte count and have no terminator.
Counts are unsigned. The payload is dense; the last axis varies fastest.

| Item | Type |
| --- | --- |
| Magic `GNUPROPD` | 8 bytes |
| Major, minor | 2 x `uint16` |
| Flags (`1` means CRC32 present) | `uint32` |
| Metadata, axis, field counts | 3 x `uint32` |
| Metadata entries | repeated string key, string value |
| Axes | repeated string name, string unit, `uint8` scale, `uint64` node count, binary64 nodes |
| Fields | repeated string name, string unit, `uint64` value count, binary64 values |
| CRC32 | `uint32` |

Scale `0` is linear and `1` is logarithmic. The CRC32 covers everything after
the magic through the last field value. Readers reject unknown flags, newer
incompatible versions, invalid tables, checksum failures, trailing bytes, and
allocations beyond configurable limits.

Format versions describe the envelope. Each physical table type must also have
a metadata `schema` identifier. Current physics schemas are documented in
[photopion-continuous-loss.md](photopion-continuous-loss.md),
[photopion-secondary-production.md](photopion-secondary-production.md),
[proton-pair-production-loss.md](proton-pair-production-loss.md), and
[gamma-gamma-optical-depth.md](gamma-gamma-optical-depth.md).
