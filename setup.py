from setuptools import setup
from setuptools_rust import Binding, RustExtension

rust_extensions = [
    RustExtension(
        "kd_ragtag._rust_core",
        path="crates/kd-ragtag-core/Cargo.toml",
        binding=Binding.PyO3,
        py_limited_api=True,
        features=["extension-module"],
    )
]

setup(
    rust_extensions=rust_extensions,
)
