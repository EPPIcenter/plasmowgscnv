# Third-party licenses

plasmowgscnv is licensed under [GPL-3.0](LICENSE). It includes code and data adapted from the project
below, which remain under their original license.

## malariagen-pf8-cnv-calling

Source: <https://github.com/malariagen/malariagen-pf8-cnv-calling>

Adapted, with changes:

- the GATK gCNV steps and settings (`modules/local/gcnv/main.nf`, `src/pf_cnv/intervals.py`,
  `conf/params/pf_cnv.config`)
- the rules that turn gCNV output into calls (`src/pf_cnv/genotype.py`)
- the counting of read pairs at known breakpoints (`src/pf_cnv/faceaway.py`)
- the breakpoint, call-region and genome-region tables (`assets/breakpoints_*.tsv`,
  `assets/call_regions.onebased.tsv`, `assets/regions-2026_07.onebased.txt`)

```text
MIT License

Copyright (c) 2021 - 2025 Genome Research Ltd.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
