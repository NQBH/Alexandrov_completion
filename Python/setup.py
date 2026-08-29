from setuptools import setup, find_packages

setup(
    name="az_topology",
    version="1.0.0",
    description="Python/ML native computational engine for Alexandrov Completions and Ahlswede-Zhang Obstructions.",
    author="NQBH",
    packages=find_packages(),
    install_requires=[
        "numpy>=1.20.0"
    ],
    python_requires=">=3.8",
)
