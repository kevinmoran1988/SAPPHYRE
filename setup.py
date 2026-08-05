from setuptools import find_packages, setup

setup(
    name="sapphyre",
    version="0.9.16",
    description="An assembly-less solution for processing high-throughput sequencing reads for phylogenetics",
    long_description=open("README.md").read(),
    long_description_content_type="text/markdown",
    url="https://github.com/kevinmoran1988/SAPPHYRE",
    author="Kevin Moran",
    author_email="thernn8891@gmail.com",
    maintainer="Ashton Pooley",
    maintainer_email="admin@ashi.digital",
    packages=find_packages(where="."),
    zip_safe=False,
    entry_points={
        "console_scripts": [
            "sapphyre = sapphyre.__main__:main",
        ],
    },
    dependency_links=[
        'https://pypi.org/simple/',
    ],
    keywords=[
        "phylogenetics",
        "bioinformatics",
        "genomics",
        "phylogenomics",
        "phylogeny",
        "bio",
        "assembly",
        "sequencing",
    ],
    platforms="any",
    classifiers=[
        "Natural Language :: English",
        "Environment :: Console",
        "Development Status :: 2 - Pre-Alpha",
        "Intended Audience :: Science/Research",
        "Operating System :: OS Independent",
        "Programming Language :: Python",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Topic :: Scientific/Engineering",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "Topic :: Software Development :: Libraries :: Python Modules",
    ]
)
