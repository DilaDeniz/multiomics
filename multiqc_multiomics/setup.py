"""MultiQC plugin for multiomics reports. Install with ``pip install .``."""

from setuptools import find_packages, setup

setup(
    name="multiqc_multiomics",
    version="0.2.0",
    author="DilaDeniz",
    description="MultiQC plugin for multiomics reports",
    url="https://github.com/DilaDeniz/multiomics",
    license="Apache-2.0",
    packages=find_packages(),
    python_requires=">=3.9",
    install_requires=["multiqc>=1.25"],
    entry_points={
        "multiqc.modules.v1": ["multiomics = multiqc_multiomics:MultiqcModule"],
        # Tells MultiQC which files belong to the module.
        "multiqc.hooks.v1": ["before_config = multiqc_multiomics:register"],
    },
)
