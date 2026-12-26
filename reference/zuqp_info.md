# What zuqp is built from

Reports zuqp's version and the release of DAQP it bundles, for bug
reports and for checking that two machines solve with the same solver.

## Usage

``` r
zuqp_info()
```

## Value

A list with four fields:

- `version`: zuqp's version, a string.

- `daqp_release`: the DAQP release bundled, a string such as
  `"v0.12.1"`.

- `daqp_commit`: the full commit hash of that release, a string.

- `patches`: the names of the local patches applied to DAQP, a character
  vector, empty when there are none.

## Details

zuqp compiles a copy of DAQP's C sources, unchanged unless `patches`
lists a local patch. The package's `src/vendor/PROVENANCE` records the
same release and commit, with the checksum of every bundled file.

## Examples

``` r
zuqp_info()
#> $version
#> [1] "0.0.0.9000"
#> 
#> $daqp_release
#> [1] "v0.12.1"
#> 
#> $daqp_commit
#> [1] "08b456a40387969999c977dc51a6b4cbf4569deb"
#> 
#> $patches
#> character(0)
#> 
```
