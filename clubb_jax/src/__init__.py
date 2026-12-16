"""Apply compiler and precision policy before loading the CLUBB JAX model.

Importing any model submodule configures the CPU workaround through
clubb_jax.backends.cpu.configure_environment, also used by the launcher.
The compiler defect is documented at https://github.com/jax-ml/jax/issues/42185.
CLUBB_JAX_ACCELERATOR selects the backend; CPU is the default. Import the model
before initializing a JAX backend, or restart an already initialized process.

Importing this package also applies the CLUBB_JAX_PRECISION selection before any
submodule creates JAX arrays.
"""

import os

from clubb_jax.backends import cpu

_accelerator = os.environ.get("CLUBB_JAX_ACCELERATOR", "cpu").strip().lower()
if _accelerator == "cpu":
    cpu.configure_environment(os.environ)

from clubb_jax.src.CLUBB_core.clubb_precision import configure_jax_precision

configure_jax_precision()


def _vertical_unroll(value: str) -> int | bool:
    """Return the number of successive vertical iterations to compile together."""
    value = value.strip().lower()
    if value == "full":
        return True
    if value.isdecimal() and int(value) > 0:
        return int(value)
    raise ValueError("CLUBB_JAX_VERTICAL_UNROLL must be a positive integer or 'full'")


VERTICAL_UNROLL = _vertical_unroll(os.environ.get("CLUBB_JAX_VERTICAL_UNROLL", "1"))
