# Native CLASS Python interface

Build the patched CLASS source with the same Python interpreter and NumPy ABI used for the pipeline. The extension is platform- and interpreter-specific.

Install the build dependencies (Cython, setuptools and NumPy) in the intended environment, then run from the repository root:

```bash
PYTHON_BIN="$(command -v python)" bash scripts/build_external.sh
export PYTHONPATH="$PWD/external/class/python:$PWD${PYTHONPATH:+:$PYTHONPATH}"
python -c 'from classy import Class; print(Class)'
python -m pytest tests
```

The build script compiles the extension in place. Rebuild it after changing Python or NumPy ABI. Existing compiled extensions may be incompatible even when their filenames match. The build also compiles AlterBBN and requires the documented native toolchain.
