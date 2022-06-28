#!/usr/bin/env python

import setuptools

with open("README.md", "r") as fh:
    long_description = fh.read()

setuptools.setup(
    name="pooling_scheme",
    version="0.0.1",
    author="Bartosz Bartmanski",
    author_email="bartosz.bartmanski@embl.de",
    description="Python package for generating pooling schemes.",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://git.embl.de/BartoszBartmanski/pooling_scheme",
    python_requires='>=3.8',
    install_requires=[
        "numpy", "scipy", "pandas"
    ],
    packages=setuptools.find_packages(),
    entry_points={
        'console_scripts': [
            'pooling-scheme = pooling_scheme.cli:Interface',
        ],
    }
)
