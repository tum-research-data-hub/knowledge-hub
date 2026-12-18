---
title: File formats
authors: [David Koch, Frederik Dröst]
slug: /general-knowledge/file-formats
sidebar_position: 2
---

A file format specifies the way information is encoded in a file on disk. Depending on the type of data that are to be stored, different file formats are appropriate.

Choosing the most optimal file format for research data can lead to drastic improvements in terms of used disk space, used memory while reading and processing speed.

Some data are so domain-specific that new file formats have been invented but there are lots of file formats that serve a general purpose and lend themselves to a wide variety of usecases in a scientific context.

## Text-based file formats
Text-based file formats are, while not necessarily designed to be written by a human, human-readable as the information they contain is encoded as text that may be inspected or modified via a simple text editor.
They are optimal to store information that is meant to be read or changed by a human such as configuration files, small amounts of data that need to be stored in a most portable way and of course any data that are inherently related to text or speech.

| Name | File suffix | Notes | How to read |
| --- | --- | --- | --- |
| JSON | `.json` | nested data | text editor / json library in any programming language |
| yaml | `.yaml` / `.yml` | nested data | text editor / yaml library in any programming language |
| XML | `.xml` | nested data | text editor / xml library in any programming language |
| CSV | `.csv` | tabular data | text editor / python (pandas, polars) / csv library in any programming language |

## Binary file formats
While technically all files on a computer are binary, "binary files" refers to all file formats that are not text.
Even though it is possible to find a textual representation for all kinds of data, doing so introduces overhead both in disk space and needed processing power.
Hence, storing data in a binary format is mostly a matter of efficiency, although it can have an enormous impact.

Here we only list general purpose file formats for tabular data:

| Name | File suffix | Notes | How to read |
| --- | --- | --- | --- |
| [Parquet](https://parquet.apache.org/) | `.parquet` | columnar storage; supports boolean and numerical data, byte arrays, geospatial data, nested data and logical types | python (pandas, polars), Apache Arrow (C/C++, Julia, MATLAB, Python, R and many more) |
| [HDF5](https://www.hdfgroup.org/) | `.hdf5` / `.h5` | hierarchical format for large numerical arrays and datasets; widely used in scientific computing and deep learning; supports metadata and compression | python (h5py, pandas), MATLAB, R (rhdf5), C/C++, Julia |
| [Arrow IPC / Feather](https://arrow.apache.org/) | `.arrow` / `.feather` | columnar in-memory format; optimized for fast read/write with zero-copy access; less compression than Parquet but faster I/O | python (pandas, polars), Apache Arrow (C/C++, Julia, R and many more) |
| [NetCDF](https://www.unidata.ucar.edu/software/netcdf/) | `.nc` / `.nc4` | array-oriented format popular in climate science, meteorology, and oceanography; supports metadata and unlimited dimensions | python (netCDF4, xarray), MATLAB, R (ncdf4), C/C++, Fortran, Java |
| [Zarr](https://zarr.dev/) | `.zarr` (directory) | chunked, compressed N-dimensional arrays; cloud-friendly (S3, GCS); can serve as an alternative to HDF5 for large-scale parallel I/O | python (zarr, xarray), Julia |
| [NumPy binary](https://numpy.org/doc/stable/reference/generated/numpy.save.html) | `.npy` / `.npz` | simple format for serializing NumPy arrays; `.npz` bundles multiple arrays in a zip archive | python (numpy) |

A **self-describing** file format embeds enough metadata within the file itself that the data can be understood without external documentation, including field names, data types, dimensions, and optionally units or descriptions. This is particularly important for long-term archiving and reproducibility, as the file remains interpretable independently of the software or context that produced it.

Among the formats listed, HDF5 and NetCDF offer the richest self-description: both support arbitrary user-defined attributes at the file, group, and variable level, making it possible to embed units, coordinate systems, author information, and provenance directly alongside the data.
Parquet is also fully self-describing with respect to schema (field names and types are stored in the file footer), though it has no built-in convention for semantic metadata like units.
Arrow IPC similarly embeds the schema but leaves semantic metadata to the application.
NumPy's `.npy` format only records the array's dtype and shape,  there are no field names or any semantic context.
Zarr stores its metadata in external JSON sidecar files rather than inside the data files themselves.

## Archival considerations

When selecting a file format for **long-term preservation**, consider these questions:

- **Is the format widely used?** Formats with broad adoption are more likely to remain readable in the future.
- **Is it open and license-free?** Open-source formats don't depend on proprietary software that may become unavailable.
- **How complex is the format?** Simpler formats are easier to decode with future tools. When in doubt, simpler is better.
- **Does compression cause data loss?** Lossy compression (e.g., JPEG for images) permanently discards information.

For archiving, prefer **open, widely-adopted formats** such as CSV, PDF/A, TIFF, or domain-specific standards. The [LZV.NRW interactive overview](https://www.lzv.nrw/dateiformate/) allows you to search and filter file formats suitable for archiving.

**Further information:** [TUM Research Data Hub — Archive Data](https://web.tum.de/en/researchdata/support-information/archive-data/)
