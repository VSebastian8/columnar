# columnar
 
Tool for transposing an msa.

```sh
git clone https://github.com/VSebastian8/columnar && cd columnar
git submodule update --init --recursive ext/htslib
(cd ext/htslib && autoreconf -i && ./configure && make)
```

Change variables:
- [`Input`](./src/columnar.cpp#L8): fasta file (row-major)
- [`Output`](./src/columnar.cpp#L9): transposed msa txt file (column-major)

```sh
make
./columnar
```
