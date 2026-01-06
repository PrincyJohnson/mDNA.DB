"""
Setup script for DNA Methylation and SNP Analysis Tool
"""

from setuptools import setup, find_packages
from pathlib import Path

# Read README for long description
readme_file = Path(__file__).parent / "README.md"
long_description = readme_file.read_text() if readme_file.exists() else ""

setup(
    name="methylation-snp-analyzer",
    version="1.0.0",
    description="Analyze Illumina EPIC 850k methylation data and find nearby causal SNPs",
    long_description=long_description,
    long_description_content_type="text/markdown",
    author="Your Name",
    author_email="your.email@example.com",
    url="https://github.com/yourusername/mDNA.DB",
    packages=find_packages(),
    install_requires=[
        "numpy>=1.24.0",
        "pandas>=2.0.0",
        "pysam>=0.21.0",
        "pyBigWig>=0.3.18",
        "requests>=2.31.0",
        "biopython>=1.81",
        "pybedtools>=0.9.0",
        "matplotlib>=3.7.0",
        "seaborn>=0.12.0",
        "pyarrow>=12.0.0",
        "tqdm>=4.65.0",
    ],
    python_requires=">=3.8",
    entry_points={
        "console_scripts": [
            "methylation-analyzer=methylation_analyzer.main:main",
        ],
    },
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
    ],
)



