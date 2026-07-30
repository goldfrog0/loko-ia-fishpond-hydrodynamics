from setuptools import find_packages, setup

setup(
    name="lokoia",
    version="0.1.0",
    packages=find_packages(exclude=["tests", "tests.*"]),
    install_requires=[
        "numpy",
        "pandas",
        "matplotlib",
        "requests",
    ],
)
