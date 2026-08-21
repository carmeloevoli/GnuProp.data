# Binary table format, versions 1.0 and 1.1

All integers and IEEE-754 binary64 values are little-endian. Strings are UTF-8
byte sequences prefixed by an unsigned 32-bit byte count and have no terminator.
Counts are unsigned. The payload is dense; the last axis varies fastest.

## Common envelope

| Item | Type |
| --- | --- |
| Magic `GNUPROPD` | 8 bytes |
| Major, minor | 2 x `uint16` |
| Flags | `uint32` |
| Metadata, axis, field counts | 3 x `uint32` |
| Metadata entries | repeated string key, string value |
| Axes | encoding selected by the flags |
| Fields | repeated string name, string unit, `uint64` value count, binary64 values |
| CRC32 | `uint32` |

Flag bit 0 means that CRC32 is present and is required. Flag bit 1 selects the
compact regular-axis encoding introduced by version 1.1. Unknown bits are
rejected. The CRC32 covers everything after the magic through the last field
value.

Axis scale `0` is linear and `1` is logarithmic.

## Explicit axes: version 1.0

Generator master tables use the original encoding because author-model grids
may be irregular:

```text
string name
string unit
uint8 scale
uint64 node_count
binary64 node[node_count]
```

## Compact regular axes: version 1.1

Published `scalar-transport-table-v1` files set flag bit 1. Every axis is:

```text
string name
string unit
uint8 scale
uint64 node_count
binary64 physical_minimum
binary64 physical_maximum
binary64 coordinate_step
```

For a linear axis, `coordinate_step = dx`. For a logarithmic axis,
`coordinate_step = d(ln x)`. The descriptor is redundant enough to validate:

```text
coordinate_step = [C(maximum)-C(minimum)] / (node_count-1),
C(x) = x       for a linear axis,
C(x) = ln(x)   for a logarithmic axis.
```

The generic table view can reconstruct axis nodes from this descriptor. The C++
scalar transport interpolator retains `minimum`, `maximum`, `node_count` and
`coordinate_step` and computes brackets arithmetically; its query path does not
search an axis array. A compact scalar file must contain exactly one field
named `value`, so only the scalar grid occupies the payload.

Readers reject incompatible versions, invalid axis descriptors, unknown flags,
invalid tables, checksum failures, trailing bytes, and allocations beyond
configurable limits.

Format versions describe the envelope. Physical meaning is versioned
independently by the metadata `schema`. Generator master schemas are documented
in the process notes; the public transport schema and its identity metadata are
documented in [the official table set](official-tables.md) and
[consuming the tables](consuming-tables.md).
