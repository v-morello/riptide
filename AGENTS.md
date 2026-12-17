### Commands

- Expect `uv` to be globally available.
- Expect the package to be installed in a `.venv` subdirectory with all extra dependencies.
- Pause and warn the user if the above two conditions are not met.
- Run pytest and ruff via `uv run`
- After completing all Python edits for a task, run `ruff format` then `ruff check --fix --unsafe-fixes`.
- Only run ruff on contents of the `src` and `tests` directories, unless explicitly asked.
- For focused changes, run the relevant tests. Use `make test` to run the full test suite; `make docs` builds the docs. If a check is skipped, state why.

### Tests
 
- Name tests so the name alone is fully unambiguous: include the subject, the condition, and the outcome. For error cases, include the exception type (e.g. `test_path_context_raises_value_error_if_output_dir_contains_ms_subdir`). For success cases, describe what is returned or asserted (e.g. `test_path_context_resolves_relative_path_fields_to_absolute_paths`).

### Pull Request (PR) descriptions

- When asked to write a PR description, keep it concise and focused on high-level changes. Output only the description as Markdown inside a fenced `markdown` code block (not rendered Markdown) with no surrounding commentary.

### Changelog edits

- Follow the style and conventions established in the file. Only describe user-facing changes and be concise. Don't describe implementation details unless they are high-impact.
- Unreleased changes should be under a section called "Development" at the top of the file.
