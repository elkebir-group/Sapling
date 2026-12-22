"""The Python module fastppm with the copy-number solver, or an ImportError that says how to get it."""
_HOW = ("Sapling-CN needs the Python module fastppm built from the copy-number branch of fastppm, on PYTHONPATH "
        "(sapling/cn/README.md, Setup)")
try:
    import fastppm
except ImportError as e:
    raise ImportError(f"{_HOW}: {e}") from e
if not hasattr(fastppm, "regress_copy_number"):
    raise ImportError(f"{_HOW}: the fastppm found ({getattr(fastppm, '__file__', None)}) has no regress_copy_number")
