There are two ways of installing SnapTools now, snaptools will be available on Anaconda very soon.

1. Install from PyPi
```bash
$ pip install snaptools==1.2.3
```

2. Install from source
```bash
$ git clone https://github.com/r3fang/snaptools.git
$ cd snaptools
$ pip install -e . --user
$ ./bin/snaptools
```

However, sometime we found it failed on MAC OS system because neither of the methods successfully installed dependency `pysam` and `pybedtools`. This seems to be a general problem for these two packages. To solve this issue, we recommend to pre-install these two packages and the best way off course is through anaconda

```bash
$ conda install -c bioconda pysam 
$ conda install -c bioconda pybedtools 
$ pip install snaptools==1.2.3
```
