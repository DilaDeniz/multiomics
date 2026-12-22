# multiomics-wasm

Runs the multiomics analysis engine in the browser. Files never leave the device.

The statistics come from the same crates as the command-line tool, and the
parsers are compiled from the same source files, so results agree. Not
available in the browser: analyses that need a reference genome or BAM files,
raw-count differential expression, and the optional modules.

## Build

```bash
cargo install wasm-pack --locked
wasm-pack build wasm --target web --release   # writes wasm/pkg/

# GitHub Pages serves docs/ from the main branch
cp wasm/index.html wasm/pkg/multiomics_wasm{.js,.d.ts,_bg.wasm,_bg.wasm.d.ts} docs/
```

## Usage

```javascript
import init, { analyze_all } from './pkg/multiomics_wasm.js';

await init();
const bytes = async url => new Uint8Array(await (await fetch(url)).arrayBuffer());

// Plain or gzip-compressed; pass an empty Uint8Array for a file you don't have.
// The optional last argument is the sequenced territory in Mb (for TMB).
const result = JSON.parse(analyze_all(
  await bytes('sample.vcf.gz'), await bytes('expr.tsv'), new Uint8Array(0), 35));
if (result.error) throw new Error(result.error);
```
