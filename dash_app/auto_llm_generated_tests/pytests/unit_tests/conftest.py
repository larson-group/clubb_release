"""Shared fixtures for dashboard unit tests."""
import pytest


@pytest.fixture
def cuda_backend(monkeypatch):
    """Exercise real CUDA argument and environment handling even on Metal hosts."""
    from clubb_jax import backends

    monkeypatch.setattr(backends, "native_gpu_accelerator", lambda: "cuda13")
