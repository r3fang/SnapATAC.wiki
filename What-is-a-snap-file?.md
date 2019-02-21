snap (Single-Nucleus Accessibility Profiles) file is a hierarchically structured hdf5 file that is specially designed for storing single nucleus ATAC-seq datasets. A snap file (version 4) contains the following sessions: header (HD), cell-by-bin accessibility matrix (AM), cell-by-peak matrix (PM), cell-by-gene matrix (GM), barcode (BD) and fragment (FM).

* HD session contains snap-file version, created date, alignment and reference genome information.
* BD session contains all unique barcodes and corresponding meta data.
* AM session contains cell-by-bin matrices of different resolutions (or bin sizes).
* PM session contains cell-by-peak count matrix. PM session contains cell-by-gene count matrix.
* FM session contains all usable fragments for each cell. Fragments are indexed for fast search.
Detailed information about snap file can be found [here](https://github.com/r3fang/SnapTools/blob/master/docs/snap_format.docx).


