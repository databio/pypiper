# Contributing

We welcome contributions in the form of pull requests.

If you change the package source code, please run the tests and the linter from the repository root before opening a pull request:

```console
uv pip install -e ".[test]"
pytest tests
ruff check . && ruff format --check .
```
