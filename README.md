# bio-data-tool
* for the HMDP data, i changed the name of the first column to `Strains` since the name was empty originally
* to run:
  * `pip install -r requirements.txt`
  * `python stack_python_gui.py`

## Gemini Schema Inference (Prompt-First)
CSV loading uses Gemini schema inference.

Workflow:
1. Click `Load CSV`.
2. Optionally fill `Describe CSV format / assumptions`.
3. Gemini infers measurement columns and class mappings.
4. If Gemini is unsure, the app opens a clarification dialog and asks one focused question.
5. Review/edit the inferred schema in the preview dialog, then plot.

The app no longer requires user-managed profile JSON from the UI. It uses built-in defaults.

## Environment Setup
### Windows PowerShell (current terminal)
```powershell
$env:GEMINI_API_KEY="your api key"
$env:GEMINI_MODEL="gemini-2.5-flash"
$env:GEMINI_TIMEOUT_SEC="90"
python .\stack_python_gui.py
```

### Windows PowerShell (persist for future terminals)
```powershell
setx GEMINI_API_KEY "your API key"
setx GEMINI_MODEL "gemini-2.5-flash"
setx GEMINI_TIMEOUT_SEC "90"
```
Open a new terminal after `setx`.

### macOS/Linux bash/zsh (current terminal)
```bash
export GEMINI_API_KEY="your API key"
export GEMINI_MODEL="gemini-2.5-flash"
export GEMINI_TIMEOUT_SEC="90"
python stack_python_gui.py
```

### macOS/Linux bash/zsh (persist for future terminals)
Add to `~/.zshrc` or `~/.bashrc`:
```bash
export GEMINI_API_KEY="your API key"
export GEMINI_MODEL="gemini-2.5-flash"
export GEMINI_TIMEOUT_SEC="90"
```

## Optional Tuning
* `GEMINI_SCHEMA_CHAT_MAX_ROUNDS` (default `2`): max clarification rounds before failing.
* `GEMINI_TIMEOUT_SEC` (default `90`): request timeout in seconds.

## Cost Notes
* Gemini API has a free tier with request/token limits.
* Student offers for Gemini app/Google AI Pro do not automatically provide Gemini API credits.
* Pricing/limits: https://ai.google.dev/gemini-api/docs/pricing
