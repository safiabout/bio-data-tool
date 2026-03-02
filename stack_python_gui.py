import hashlib
import json
import os
import re
import tkinter as tk
from tkinter import filedialog, messagebox
from urllib import error as urlerror
from urllib import parse as urlparse
from urllib import request as urlrequest

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_PROFILE_PATH = os.path.join(SCRIPT_DIR, "import_profile.json")

dataset = None
bar_chart_frame = None
pie_chart_container = None
lipid_checkbox_frame = None
lipid_checkboxes = {}
plot_button = None
schema_hint_text = None
use_llm_var = None
schema_status_var = None
profile_status_var = None
measurement_columns = []
column_to_lipid_class = {}
schema_cache = {}
import_profile = {}
profile_source_label = "built-in defaults"
profile_init_warning = None

plot_customization = {}
plot_customization_history = []
viz_change_log = []
viz_request_text = None
applied_changes_text = None
apply_viz_button = None
undo_viz_button = None

APP_BG = "#eef3fa"
PANEL_BG = "#ffffff"
SECTION_BG = "#f7f9fc"
BORDER_COLOR = "#d7e0ec"
TEXT_PRIMARY = "#162337"
TEXT_MUTED = "#64758b"
ACCENT_COLOR = "#1f6feb"
ACCENT_HOVER = "#185bc2"
ACCENT_DISABLED = "#9dbcf4"

FONT_TITLE = ("Segoe UI", 16, "bold")
FONT_SECTION = ("Segoe UI", 10, "bold")
FONT_BODY = ("Segoe UI", 10)
FONT_SMALL = ("Segoe UI", 9)
FONT_CHECKBOX = ("Segoe UI", 11)
FONT_MONO = ("Consolas", 9)


def apply_button_style(button, variant="secondary", enabled=True):
    button.configure(
        font=FONT_BODY,
        relief=tk.FLAT,
        bd=0,
        highlightthickness=0,
        padx=12,
        pady=6,
        cursor="hand2" if enabled else "",
    )

    if variant == "primary":
        if enabled:
            button.configure(
                bg=ACCENT_COLOR,
                fg="white",
                activebackground=ACCENT_HOVER,
                activeforeground="white",
                disabledforeground="white",
            )
        else:
            button.configure(
                bg=ACCENT_DISABLED,
                fg="white",
                activebackground=ACCENT_DISABLED,
                activeforeground="white",
                disabledforeground="white",
            )
    else:
        if enabled:
            button.configure(
                bg=SECTION_BG,
                fg=TEXT_PRIMARY,
                activebackground="#e6edf8",
                activeforeground=TEXT_PRIMARY,
                disabledforeground=TEXT_MUTED,
            )
        else:
            button.configure(
                bg="#e8edf4",
                fg="#92a0b5",
                activebackground="#e8edf4",
                activeforeground="#92a0b5",
                disabledforeground="#92a0b5",
            )


def set_button_enabled(button, enabled=True, variant="secondary"):
    button.configure(state=tk.NORMAL if enabled else tk.DISABLED)
    apply_button_style(button, variant=variant, enabled=enabled)


def create_styled_button(parent, text, command, width=14, height=1, variant="secondary", state=tk.NORMAL):
    button = tk.Button(
        parent,
        text=text,
        command=command,
        width=width,
        height=height,
        state=state,
    )
    set_button_enabled(button, enabled=(state != tk.DISABLED), variant=variant)
    return button


def style_text_widget(widget):
    widget.configure(
        bg="#fbfdff",
        fg=TEXT_PRIMARY,
        insertbackground=TEXT_PRIMARY,
        relief=tk.FLAT,
        bd=1,
        padx=8,
        pady=6,
        highlightthickness=1,
        highlightbackground=BORDER_COLOR,
        highlightcolor=ACCENT_COLOR,
    )


def get_lipid_class(col_name):
    match = re.match(r"[A-Za-z]+", str(col_name))
    return match.group(0) if match else None


def get_schema_hint_text():
    if schema_hint_text is None:
        return ""
    return schema_hint_text.get("1.0", tk.END).strip()


def get_default_import_profile():
    return {
        "metadata_columns_count": 6,
        "measurement_start_col": None,
        "delimiter": ",",
        "decimal": ".",
        "id_columns": [],
        "class_regex": r"[A-Za-z]+",
        "numeric_threshold": 0.8,
        "preview_max_columns": 200,
        "llm_max_columns": 12,
        "llm_max_rows": 12,
        "llm_max_cell_chars": 80,
    }


def normalize_import_profile(profile_data):
    defaults = get_default_import_profile()
    merged = dict(defaults)

    if isinstance(profile_data, dict):
        for key in defaults:
            if key in profile_data:
                merged[key] = profile_data[key]

    try:
        merged["metadata_columns_count"] = max(0, int(merged.get("metadata_columns_count", defaults["metadata_columns_count"])))
    except Exception:
        merged["metadata_columns_count"] = defaults["metadata_columns_count"]

    measurement_start = merged.get("measurement_start_col")
    if measurement_start in (None, "", "null", "None"):
        merged["measurement_start_col"] = None
    else:
        try:
            merged["measurement_start_col"] = max(0, int(measurement_start))
        except Exception:
            merged["measurement_start_col"] = defaults["measurement_start_col"]

    delimiter = str(merged.get("delimiter", defaults["delimiter"])) or defaults["delimiter"]
    merged["delimiter"] = delimiter

    decimal = str(merged.get("decimal", defaults["decimal"])) or defaults["decimal"]
    merged["decimal"] = decimal

    id_columns = merged.get("id_columns", defaults["id_columns"])
    if not isinstance(id_columns, list):
        id_columns = defaults["id_columns"]
    merged["id_columns"] = [str(col).strip() for col in id_columns if str(col).strip()]

    class_regex = str(merged.get("class_regex", defaults["class_regex"])) or defaults["class_regex"]
    try:
        re.compile(class_regex)
        merged["class_regex"] = class_regex
    except re.error:
        merged["class_regex"] = defaults["class_regex"]

    try:
        numeric_threshold = float(merged.get("numeric_threshold", defaults["numeric_threshold"]))
    except Exception:
        numeric_threshold = defaults["numeric_threshold"]
    merged["numeric_threshold"] = min(1.0, max(0.0, numeric_threshold))

    try:
        merged["preview_max_columns"] = max(1, int(merged.get("preview_max_columns", defaults["preview_max_columns"])))
    except Exception:
        merged["preview_max_columns"] = defaults["preview_max_columns"]
    merged["preview_max_columns"] = min(1000, merged["preview_max_columns"])

    for key, default_value in (
        ("llm_max_columns", defaults["llm_max_columns"]),
        ("llm_max_rows", defaults["llm_max_rows"]),
        ("llm_max_cell_chars", defaults["llm_max_cell_chars"]),
    ):
        try:
            merged[key] = max(1, int(merged.get(key, default_value)))
        except Exception:
            merged[key] = default_value

    # Keep prompts intentionally small to avoid rate-limit and timeout spikes.
    merged["llm_max_columns"] = min(12, merged["llm_max_columns"])
    merged["llm_max_rows"] = min(12, merged["llm_max_rows"])
    merged["llm_max_cell_chars"] = min(200, merged["llm_max_cell_chars"])

    return merged


def load_import_profile_from_path(path):
    with open(path, "r", encoding="utf-8") as profile_file:
        profile_data = json.load(profile_file)
    if not isinstance(profile_data, dict):
        raise ValueError("Profile JSON must contain an object at the top level.")
    return normalize_import_profile(profile_data)


def update_profile_status_label():
    if profile_status_var is not None:
        profile_status_var.set(f"Profile: {profile_source_label}")


def initialize_import_profile():
    global import_profile, profile_source_label, profile_init_warning

    import_profile = get_default_import_profile()
    profile_source_label = "built-in defaults (no external profile required)"
    profile_init_warning = None


def get_default_plot_customization():
    return {
        "title": "Lipid class composition",
        "ylabel": "Average lipid abundance",
        "xlabel": "All Samples",
        "legend_title": "Lipid class",
        "colormap": "tab20",
        "color_overrides": {},
    }


def load_profile_file():
    global import_profile, profile_source_label

    file_path = filedialog.askopenfilename(
        title="Select Import Profile JSON",
        filetypes=[("JSON files", "*.json")],
        initialdir=SCRIPT_DIR,
    )
    if not file_path:
        return

    try:
        import_profile = load_import_profile_from_path(file_path)
        profile_source_label = os.path.basename(file_path)
        update_profile_status_label()
        messagebox.showinfo("Profile Loaded", f"Loaded profile from:\n{file_path}")
    except Exception as exc:
        messagebox.showerror("Profile Error", f"Could not load profile JSON.\n\n{exc}")


def infer_class_name(col_name, class_regex):
    name = str(col_name)
    try:
        match = re.match(class_regex, name)
    except re.error:
        match = None

    if not match:
        return get_lipid_class(name) or "Unknown"

    if match.lastindex:
        value = match.group(1)
    else:
        value = match.group(0)

    value = str(value).strip()
    return value if value else "Unknown"


def select_llm_columns(df, max_columns=12, metadata_columns=6):
    all_columns = [str(col) for col in df.columns.tolist()]
    if len(all_columns) <= max_columns:
        return all_columns

    metadata_count = min(metadata_columns, max_columns, len(all_columns))
    metadata_slice = all_columns[:metadata_count]
    measurement_slice = all_columns[metadata_count:]
    remaining_slots = max_columns - len(metadata_slice)

    if remaining_slots <= 0 or not measurement_slice:
        return all_columns[:max_columns]

    if len(measurement_slice) <= remaining_slots:
        return metadata_slice + measurement_slice

    sampled_indices = np.linspace(0, len(measurement_slice) - 1, num=remaining_slots, dtype=int)
    sampled_measurements = [measurement_slice[idx] for idx in sampled_indices]

    selected_columns = []
    for col in metadata_slice + sampled_measurements:
        if col not in selected_columns:
            selected_columns.append(col)
    return selected_columns[:max_columns]


def make_llm_sample_rows(df, selected_columns, max_rows=12, max_cell_chars=80):
    column_lookup = {str(col): col for col in df.columns}
    resolved_columns = [col for col in selected_columns if col in column_lookup]

    sample_rows = []
    for _, row in df.head(max_rows).iterrows():
        row_dict = {}
        for col_name in resolved_columns:
            value = row[column_lookup[col_name]]
            if pd.isna(value):
                row_dict[col_name] = None
            elif isinstance(value, (int, float, np.integer, np.floating)):
                row_dict[col_name] = float(value)
            else:
                row_dict[col_name] = str(value)[:max_cell_chars]
        sample_rows.append(row_dict)
    return sample_rows


def build_schema_prompt(columns, sample_rows, user_hint, prior_issue=None):
    clean_hint = user_hint if user_hint else "(No user description provided.)"
    prior_issue_block = ""
    if prior_issue:
        prior_issue_block = f"\nPrevious inference issue to fix:\n{prior_issue}\n"

    return (
        "Infer the schema for a lipid measurement CSV.\n"
        "Return only JSON. Use one of these shapes:\n"
        "{\n"
        '  "status": "ok",\n'
        '  "measurement_columns": ["colA", "colB"],\n'
        '  "column_to_class": {"colA": "CE", "colB": "TG"},\n'
        '  "rename_map": {"old_col_name": "new_col_name"}\n'
        "}\n"
        "OR\n"
        "{\n"
        '  "status": "need_clarification",\n'
        '  "question": "one concise question for the user"\n'
        "}\n"
        "Rules:\n"
        "1) measurement_columns must include only columns that represent numeric lipid measurements.\n"
        "2) column_to_class must include each measurement column.\n"
        "3) If a column should be renamed for consistency, include it in rename_map; otherwise use {}.\n"
        "4) If uncertain, return status=need_clarification with one specific question.\n"
        "5) Do not include explanations or markdown.\n\n"
        f"User description:\n{clean_hint}\n\n"
        f"{prior_issue_block}"
        f"Columns:\n{json.dumps(columns)}\n\n"
        f"Sample rows:\n{json.dumps(sample_rows)}"
    )


def build_schema_expansion_prompt(all_columns, sampled_schema, user_hint):
    clean_hint = user_hint if user_hint else "(No user description provided.)"
    return (
        "Expand a sampled schema guess to the full CSV column set.\n"
        "Return only JSON. Use one of these shapes:\n"
        "{\n"
        '  "status": "ok",\n'
        '  "measurement_columns": ["colA", "colB"],\n'
        '  "column_to_class": {"colA": "CE", "colB": "TG"},\n'
        '  "rename_map": {"old_col_name": "new_col_name"}\n'
        "}\n"
        "OR\n"
        "{\n"
        '  "status": "need_clarification",\n'
        '  "question": "one concise question for the user"\n'
        "}\n"
        "Rules:\n"
        "1) Use the sampled schema as guidance but output measurement_columns for the FULL provided column list.\n"
        "2) Keep only columns likely to be numeric lipid measurements.\n"
        "3) column_to_class must include each chosen measurement column.\n"
        "4) Do not include explanations or markdown.\n\n"
        f"User description:\n{clean_hint}\n\n"
        f"Sampled schema guess:\n{json.dumps(sampled_schema)}\n\n"
        f"All columns:\n{json.dumps(all_columns)}"
    )


def build_viz_change_prompt(current_state, lipid_classes, user_request):
    return (
        "You are a visualization customization assistant for a lipid data chart.\n"
        "Return only JSON containing the fields that should change. Return {} if nothing should change.\n\n"
        "Changeable fields:\n"
        "{\n"
        '  "title": "chart title string",\n'
        '  "ylabel": "y-axis label string",\n'
        '  "xlabel": "x-axis tick label string",\n'
        '  "legend_title": "legend header string",\n'
        '  "colormap": "matplotlib colormap name (e.g. tab20, Set2, Paired, Pastel1, Dark2, viridis, plasma, coolwarm, RdYlBu, Blues, Greens)",\n'
        '  "color_overrides": {"LipidClass": "#hexcolor or named color"}\n'
        "}\n\n"
        "Rules:\n"
        "1. Only include fields that need to change.\n"
        "2. For colormap, use valid matplotlib colormap names only.\n"
        "3. Do not include explanations or markdown.\n\n"
        f"Current plot state:\n{json.dumps(current_state, indent=2)}\n\n"
        f"Lipid classes currently shown: {json.dumps(lipid_classes)}\n\n"
        f"User request: {user_request}"
    )


def extract_json_object(text):
    raw_text = str(text).strip()
    try:
        return json.loads(raw_text)
    except json.JSONDecodeError:
        start = raw_text.find("{")
        end = raw_text.rfind("}")
        if start == -1 or end == -1 or end <= start:
            raise ValueError("LLM response did not contain a valid JSON object.")
        return json.loads(raw_text[start:end + 1])


def get_gemini_api_key():
    api_key = os.getenv("GEMINI_API_KEY", "").strip()
    if api_key:
        return api_key
    return os.getenv("GOOGLE_API_KEY", "").strip()


def call_gemini_schema(prompt_text, system_instruction="You are a data schema inference engine. Return strict JSON only."):
    api_key = get_gemini_api_key()
    if not api_key:
        raise RuntimeError(
            "GEMINI_API_KEY is not set. Create an API key in Google AI Studio and set "
            "GEMINI_API_KEY (or GOOGLE_API_KEY)."
        )

    model = os.getenv("GEMINI_MODEL", "gemini-2.5-flash").strip() or "gemini-2.5-flash"
    base_url = os.getenv("GEMINI_API_BASE_URL", "https://generativelanguage.googleapis.com/v1beta").rstrip("/")
    timeout_raw = os.getenv("GEMINI_TIMEOUT_SEC", "90")

    try:
        timeout_sec = max(10, int(timeout_raw))
    except Exception:
        timeout_sec = 90

    endpoint = f"{base_url}/models/{urlparse.quote(model, safe='')}:generateContent"

    payload = {
        "systemInstruction": {
            "parts": [{"text": system_instruction}]
        },
        "contents": [
            {
                "role": "user",
                "parts": [{"text": prompt_text}],
            }
        ],
        "generationConfig": {
            "temperature": 0,
            "responseMimeType": "application/json",
        },
    }

    request = urlrequest.Request(
        url=endpoint,
        data=json.dumps(payload).encode("utf-8"),
        headers={
            "Content-Type": "application/json",
            "x-goog-api-key": api_key,
        },
        method="POST",
    )

    try:
        with urlrequest.urlopen(request, timeout=timeout_sec) as response:
            response_json = json.loads(response.read().decode("utf-8"))
    except urlerror.HTTPError as exc:
        details = exc.read().decode("utf-8", errors="ignore")
        raise RuntimeError(f"Gemini request failed ({exc.code}) using model '{model}': {details}") from exc
    except urlerror.URLError as exc:
        raise RuntimeError(f"Gemini request failed: {exc.reason}") from exc
    except TimeoutError as exc:
        raise RuntimeError("Gemini request timed out.") from exc

    candidates = response_json.get("candidates", [])
    if isinstance(candidates, list):
        for candidate in candidates:
            if not isinstance(candidate, dict):
                continue
            parts = candidate.get("content", {}).get("parts", [])
            if not isinstance(parts, list):
                continue
            for part in parts:
                if isinstance(part, dict) and "text" in part:
                    text = str(part.get("text", "")).strip()
                    if text:
                        return text

    prompt_feedback = response_json.get("promptFeedback")
    if prompt_feedback:
        raise RuntimeError(f"Gemini returned no text content. promptFeedback={json.dumps(prompt_feedback)}")

    raise RuntimeError("Gemini returned no text content.")


def resolve_llm_provider():
    return "gemini"


def infer_schema_with_llm(df, user_hint, profile, prior_issue=None):
    max_columns = min(12, max(1, int(profile.get("llm_max_columns", 12))))
    max_rows = min(12, max(1, int(profile.get("llm_max_rows", 12))))
    max_cell_chars = min(200, max(1, int(profile.get("llm_max_cell_chars", 80))))

    columns = select_llm_columns(
        df,
        max_columns=max_columns,
        metadata_columns=int(profile.get("metadata_columns_count", 6)),
    )
    sample_rows = make_llm_sample_rows(
        df,
        columns,
        max_rows=max_rows,
        max_cell_chars=max_cell_chars,
    )
    prompt_text = build_schema_prompt(columns, sample_rows, user_hint, prior_issue=prior_issue)
    raw_response = call_gemini_schema(prompt_text)

    schema = extract_json_object(raw_response)
    if not isinstance(schema, dict):
        raise ValueError("LLM schema response must be a JSON object.")

    status = str(schema.get("status", "ok")).strip().lower()
    if status not in {"ok", "need_clarification"}:
        schema["status"] = "ok"

    # Second pass: expand from sampled 12x12 guess to full columns list using headers only.
    all_columns = [str(col) for col in df.columns.tolist()]
    if schema.get("status") == "ok" and len(all_columns) > len(columns):
        expansion_prompt = build_schema_expansion_prompt(all_columns, schema, user_hint)
        try:
            expanded_raw = call_gemini_schema(expansion_prompt)
            expanded_schema = extract_json_object(expanded_raw)
            if isinstance(expanded_schema, dict):
                expanded_status = str(expanded_schema.get("status", "ok")).strip().lower()
                if expanded_status in {"ok", "need_clarification"}:
                    if expanded_status == "need_clarification":
                        return expanded_schema

                    sample_measurements = schema.get("measurement_columns", [])
                    expanded_measurements = expanded_schema.get("measurement_columns", [])
                    if isinstance(sample_measurements, str):
                        sample_measurements = [sample_measurements]
                    if isinstance(expanded_measurements, str):
                        expanded_measurements = [expanded_measurements]

                    merged_measurements = []
                    for col in list(sample_measurements or []) + list(expanded_measurements or []):
                        col_name = str(col)
                        if col_name in all_columns and col_name not in merged_measurements:
                            merged_measurements.append(col_name)

                    sample_class_map = schema.get("column_to_class", {})
                    expanded_class_map = expanded_schema.get("column_to_class", {})
                    if not isinstance(sample_class_map, dict):
                        sample_class_map = {}
                    if not isinstance(expanded_class_map, dict):
                        expanded_class_map = {}

                    merged_class_map = {}
                    for col_name in merged_measurements:
                        class_name = expanded_class_map.get(col_name, sample_class_map.get(col_name, get_lipid_class(col_name) or "Unknown"))
                        merged_class_map[col_name] = str(class_name).strip() or "Unknown"

                    merged_rename = schema.get("rename_map", {})
                    expanded_rename = expanded_schema.get("rename_map", {})
                    if isinstance(expanded_rename, dict) and expanded_rename:
                        merged_rename = expanded_rename
                    if not isinstance(merged_rename, dict):
                        merged_rename = {}

                    if merged_measurements:
                        return {
                            "status": "ok",
                            "measurement_columns": merged_measurements,
                            "column_to_class": merged_class_map,
                            "rename_map": merged_rename,
                        }
        except Exception:
            # If expansion fails/rate-limits, keep sampled result rather than failing hard.
            pass

    return schema


def request_user_clarification(parent, question_text):
    result = {"answer": None}

    dialog = tk.Toplevel(parent)
    dialog.title("LLM Clarification Needed")
    dialog.geometry("760x360")
    dialog.configure(bg=APP_BG)
    dialog.transient(parent)
    dialog.grab_set()

    content = tk.Frame(
        dialog,
        bg=PANEL_BG,
        bd=1,
        relief=tk.SOLID,
        highlightthickness=1,
        highlightbackground=BORDER_COLOR,
    )
    content.pack(fill=tk.BOTH, expand=True, padx=12, pady=12)

    prompt_text = question_text.strip() or "Please clarify how the measurement columns are organized in the CSV."

    tk.Label(
        content,
        text="The LLM needs one clarification before continuing.",
        justify="left",
        anchor="w",
        bg=PANEL_BG,
        fg=TEXT_PRIMARY,
        font=FONT_SECTION,
    ).pack(fill=tk.X, padx=14, pady=(14, 6))

    tk.Label(
        content,
        text=prompt_text,
        justify="left",
        anchor="w",
        bg=PANEL_BG,
        fg=TEXT_MUTED,
        font=FONT_BODY,
        wraplength=730,
    ).pack(fill=tk.X, padx=14, pady=(0, 10))

    tk.Label(
        content,
        text="Your clarification:",
        justify="left",
        anchor="w",
        bg=PANEL_BG,
        fg=TEXT_PRIMARY,
        font=FONT_SECTION,
    ).pack(fill=tk.X, padx=14, pady=(0, 4))

    answer_box = tk.Text(content, height=8, wrap=tk.WORD, font=FONT_BODY)
    style_text_widget(answer_box)
    answer_box.pack(fill=tk.BOTH, expand=True, padx=14, pady=(0, 10))

    button_row = tk.Frame(content, bg=PANEL_BG)
    button_row.pack(fill=tk.X, padx=14, pady=(0, 14))

    def on_cancel():
        dialog.destroy()

    def on_submit():
        answer = answer_box.get("1.0", tk.END).strip()
        if not answer:
            messagebox.showerror("Clarification Needed", "Please enter a clarification, or click Cancel.", parent=dialog)
            return
        result["answer"] = answer
        dialog.destroy()

    create_styled_button(button_row, text="Cancel", command=on_cancel, width=14, variant="secondary").pack(
        side=tk.RIGHT,
        padx=(8, 0),
    )
    create_styled_button(button_row, text="Submit", command=on_submit, width=14, variant="primary").pack(side=tk.RIGHT)

    dialog.wait_window()
    return result["answer"]


def show_llm_guess_preview_dialog(parent, raw_schema):
    result = {"action": "cancel"}

    dialog = tk.Toplevel(parent)
    dialog.title("LLM Guess Preview")
    dialog.geometry("900x560")
    dialog.configure(bg=APP_BG)
    dialog.transient(parent)
    dialog.grab_set()

    content = tk.Frame(
        dialog,
        bg=PANEL_BG,
        bd=1,
        relief=tk.SOLID,
        highlightthickness=1,
        highlightbackground=BORDER_COLOR,
    )
    content.pack(fill=tk.BOTH, expand=True, padx=12, pady=12)

    measurement_cols = raw_schema.get("measurement_columns", [])
    rename_map = raw_schema.get("rename_map", {})
    class_map = raw_schema.get("column_to_class", {})

    measurement_count = len(measurement_cols) if isinstance(measurement_cols, list) else 0
    rename_count = len(rename_map) if isinstance(rename_map, dict) else 0
    class_count = len(class_map) if isinstance(class_map, dict) else 0

    tk.Label(
        content,
        text=(
            f"Gemini guessed: {measurement_count} measurement columns, "
            f"{class_count} class mappings, {rename_count} renames."
        ),
        justify="left",
        anchor="w",
        bg=PANEL_BG,
        fg=TEXT_PRIMARY,
        font=FONT_SECTION,
    ).pack(fill=tk.X, padx=14, pady=(14, 8))

    tk.Label(
        content,
        text="Review the inferred schema JSON before applying it:",
        justify="left",
        anchor="w",
        bg=PANEL_BG,
        fg=TEXT_MUTED,
        font=FONT_BODY,
    ).pack(fill=tk.X, padx=14, pady=(0, 6))

    text_frame = tk.Frame(content, bg=PANEL_BG)
    text_frame.pack(fill=tk.BOTH, expand=True, padx=14, pady=(0, 10))

    schema_text = tk.Text(text_frame, wrap=tk.NONE, font=FONT_MONO)
    style_text_widget(schema_text)
    schema_text.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

    scroll_y = tk.Scrollbar(text_frame, orient="vertical", command=schema_text.yview)
    scroll_y.pack(side=tk.RIGHT, fill=tk.Y)
    schema_text.configure(yscrollcommand=scroll_y.set)

    pretty_schema = json.dumps(raw_schema, indent=2, sort_keys=True)
    schema_text.insert("1.0", pretty_schema)
    schema_text.configure(state=tk.DISABLED)

    button_row = tk.Frame(content, bg=PANEL_BG)
    button_row.pack(fill=tk.X, padx=14, pady=(0, 14))

    def on_use():
        result["action"] = "use"
        dialog.destroy()

    def on_retry():
        result["action"] = "retry"
        dialog.destroy()

    def on_cancel():
        result["action"] = "cancel"
        dialog.destroy()

    create_styled_button(button_row, text="Cancel", command=on_cancel, width=14, variant="secondary").pack(
        side=tk.RIGHT,
        padx=(8, 0),
    )
    create_styled_button(button_row, text="Ask LLM Again", command=on_retry, width=14, variant="secondary").pack(
        side=tk.RIGHT,
        padx=(8, 0),
    )
    create_styled_button(button_row, text="Use This Guess", command=on_use, width=14, variant="primary").pack(side=tk.RIGHT)

    dialog.wait_window()
    return result["action"]


def infer_and_apply_schema_with_chat(df, user_hint, profile, parent, initial_schema=None):
    max_rounds_raw = os.getenv("GEMINI_SCHEMA_CHAT_MAX_ROUNDS", "2")
    try:
        max_rounds = max(0, int(max_rounds_raw))
    except Exception:
        max_rounds = 2

    running_hint = user_hint.strip()
    prior_issue = None
    use_initial_schema = isinstance(initial_schema, dict)
    last_error = None

    for round_idx in range(max_rounds + 1):
        if use_initial_schema:
            raw_schema = dict(initial_schema)
            use_initial_schema = False
        else:
            raw_schema = infer_schema_with_llm(df, running_hint, profile, prior_issue=prior_issue)

        status = str(raw_schema.get("status", "ok")).strip().lower()

        if status == "need_clarification":
            question = str(raw_schema.get("question", "")).strip()
            if round_idx >= max_rounds:
                raise ValueError(
                    "LLM still requested clarification after the maximum chat rounds. "
                    "Add more detail in 'Describe CSV format' and try again."
                )

            answer = request_user_clarification(parent, question)
            if not answer:
                raise ValueError("LLM schema inference canceled because clarification was not provided.")

            running_hint = (f"{running_hint}\n\n{answer}" if running_hint else answer).strip()
            prior_issue = None
            continue

        raw_schema.pop("status", None)
        preview_action = show_llm_guess_preview_dialog(parent, raw_schema)
        if preview_action == "cancel":
            raise ValueError("LLM schema inference canceled by user.")

        if preview_action == "retry":
            if round_idx >= max_rounds:
                raise ValueError(
                    "Reached maximum clarification rounds. Increase GEMINI_SCHEMA_CHAT_MAX_ROUNDS "
                    "or provide a better initial description."
                )

            retry_question = (
                "What should Gemini fix in this schema guess? "
                "Example: where measurements start, columns to include/exclude, class naming rules."
            )
            answer = request_user_clarification(parent, retry_question)
            if not answer:
                raise ValueError("LLM schema inference canceled because clarification was not provided.")

            running_hint = (f"{running_hint}\n\n{answer}" if running_hint else answer).strip()
            prior_issue = "User requested a revised schema guess."
            continue

        try:
            normalized_df, inferred_cols, inferred_class_map = apply_schema_to_dataframe(df, raw_schema)
            return raw_schema, normalized_df, inferred_cols, inferred_class_map
        except Exception as schema_exc:
            last_error = schema_exc
            prior_issue = str(schema_exc)

            if round_idx >= max_rounds:
                raise

            fallback_question = (
                "I inferred an invalid mapping. Please clarify where numeric lipid measurement columns start, "
                "and how lipid class names should be derived."
            )
            answer = request_user_clarification(parent, fallback_question)
            if not answer:
                raise ValueError("LLM schema inference canceled because clarification was not provided.") from schema_exc

            running_hint = (f"{running_hint}\n\n{answer}" if running_hint else answer).strip()
            continue

    if last_error is not None:
        raise last_error
    raise ValueError("LLM schema inference did not return a usable schema.")


def apply_schema_to_dataframe(df, raw_schema):
    normalized_df = df.copy()
    schema = raw_schema if isinstance(raw_schema, dict) else {}

    rename_map = schema.get("rename_map", {})
    valid_rename_map = {}
    if isinstance(rename_map, dict):
        for old_name, new_name in rename_map.items():
            old_name = str(old_name)
            new_name = str(new_name).strip()
            if old_name in normalized_df.columns and new_name:
                valid_rename_map[old_name] = new_name

    if valid_rename_map:
        normalized_df = normalized_df.rename(columns=valid_rename_map)

    measurement_cols = schema.get("measurement_columns", [])
    if isinstance(measurement_cols, str):
        measurement_cols = [measurement_cols]
    if not isinstance(measurement_cols, list):
        raise ValueError("measurement_columns must be a list.")

    cleaned_measurement_cols = []
    for col in measurement_cols:
        col_name = str(col)
        if col_name in normalized_df.columns and col_name not in cleaned_measurement_cols:
            cleaned_measurement_cols.append(col_name)

    if not cleaned_measurement_cols:
        raise ValueError("LLM did not provide any valid measurement columns in the CSV.")

    class_map_input = schema.get("column_to_class", {})
    if not isinstance(class_map_input, dict):
        class_map_input = {}

    valid_cols = []
    final_class_map = {}
    for col in cleaned_measurement_cols:
        converted = pd.to_numeric(normalized_df[col], errors="coerce")
        if converted.notna().any():
            normalized_df[col] = converted
            valid_cols.append(col)
            lipid_class = class_map_input.get(col, get_lipid_class(col) or "Unknown")
            lipid_class = str(lipid_class).strip() or "Unknown"
            final_class_map[col] = lipid_class

    if not valid_cols:
        raise ValueError("No inferred measurement columns were numeric after conversion.")

    return normalized_df, valid_cols, final_class_map


def infer_schema_deterministic(df, profile):
    normalized_df = df.copy()
    all_columns = list(normalized_df.columns)
    if not all_columns:
        raise ValueError("CSV has no columns.")

    id_columns_set = {str(col).strip() for col in profile.get("id_columns", [])}
    measurement_start_col = profile.get("measurement_start_col")

    if measurement_start_col is None:
        start_idx = int(profile.get("metadata_columns_count", 0))
    else:
        start_idx = int(measurement_start_col)
    start_idx = max(0, min(start_idx, len(all_columns)))

    candidate_cols = [col for col in all_columns[start_idx:] if str(col).strip() not in id_columns_set]
    if not candidate_cols:
        candidate_cols = [col for col in all_columns if str(col).strip() not in id_columns_set]
    if not candidate_cols:
        raise ValueError("No candidate measurement columns after applying profile filters.")

    threshold = float(profile.get("numeric_threshold", 0.8))
    threshold = min(1.0, max(0.0, threshold))

    def collect_numeric_columns(active_threshold):
        numeric_cols = []
        for col in candidate_cols:
            converted = pd.to_numeric(normalized_df[col], errors="coerce")
            non_null_count = int(converted.notna().sum())
            density = float(non_null_count / len(converted)) if len(converted) > 0 else 0.0
            if non_null_count > 0 and density >= active_threshold:
                normalized_df[col] = converted
                numeric_cols.append(col)
        return numeric_cols

    numeric_cols = collect_numeric_columns(threshold)
    if not numeric_cols:
        relaxed_threshold = min(0.5, max(0.1, threshold / 2))
        numeric_cols = collect_numeric_columns(relaxed_threshold)

    if not numeric_cols:
        raise ValueError(
            "Deterministic inference found no measurement columns with enough numeric values. "
            "Adjust metadata_columns_count, measurement_start_col, delimiter, or decimal in profile."
        )

    class_regex = profile.get("class_regex", r"[A-Za-z]+")
    class_map = {}
    for col in numeric_cols:
        class_map[col] = infer_class_name(col, class_regex)

    return normalized_df, numeric_cols, class_map


def infer_schema_without_llm(df):
    normalized_df = df.copy()

    candidate_cols = list(normalized_df.columns[6:]) if len(normalized_df.columns) > 6 else list(normalized_df.columns)
    numeric_cols = [col for col in candidate_cols if pd.api.types.is_numeric_dtype(normalized_df[col])]

    if not numeric_cols:
        numeric_cols = [col for col in normalized_df.columns if pd.api.types.is_numeric_dtype(normalized_df[col])]

    if not numeric_cols:
        numeric_cols = []
        for col in normalized_df.columns:
            converted = pd.to_numeric(normalized_df[col], errors="coerce")
            if converted.notna().any():
                normalized_df[col] = converted
                numeric_cols.append(col)

    if not numeric_cols:
        raise ValueError("Could not infer numeric measurement columns from CSV.")

    class_map = {}
    for col in numeric_cols:
        class_map[col] = get_lipid_class(col) or "Unknown"

    return normalized_df, numeric_cols, class_map


def get_schema_cache_key(columns, user_hint, provider, profile):
    payload = {
        "columns": [str(col) for col in columns],
        "hint": user_hint.strip(),
        "provider": provider,
        "profile": {
            "metadata_columns_count": profile.get("metadata_columns_count"),
            "measurement_start_col": profile.get("measurement_start_col"),
            "id_columns": profile.get("id_columns"),
            "class_regex": profile.get("class_regex"),
            "numeric_threshold": profile.get("numeric_threshold"),
            "llm_max_columns": profile.get("llm_max_columns"),
            "llm_max_rows": profile.get("llm_max_rows"),
        },
    }
    serialized = json.dumps(payload, sort_keys=True)
    return hashlib.sha256(serialized.encode("utf-8")).hexdigest()


def show_schema_preview_dialog(parent, inferred_columns, inferred_class_map, preview_limit=200):
    result = {
        "approved": False,
        "measurement_columns": [],
        "column_to_class": {},
    }

    if not inferred_columns:
        return result

    dialog = tk.Toplevel(parent)
    dialog.title("Confirm Inferred Schema")
    dialog.geometry("980x620")
    dialog.configure(bg=APP_BG)
    dialog.transient(parent)
    dialog.grab_set()

    content = tk.Frame(
        dialog,
        bg=PANEL_BG,
        bd=1,
        relief=tk.SOLID,
        highlightthickness=1,
        highlightbackground=BORDER_COLOR,
    )
    content.pack(fill=tk.BOTH, expand=True, padx=12, pady=12)

    editable_columns = list(inferred_columns[:preview_limit])
    remaining_columns = list(inferred_columns[preview_limit:])

    summary_text = (
        f"Inferred {len(inferred_columns)} measurement columns. "
        "Review class mappings below, uncheck any columns to exclude, then click Apply."
    )
    if remaining_columns:
        summary_text += (
            f"\nOnly the first {preview_limit} are shown for editing. "
            f"Remaining {len(remaining_columns)} columns will be kept as inferred."
        )

    tk.Label(
        content,
        text=summary_text,
        justify="left",
        anchor="w",
        bg=PANEL_BG,
        fg=TEXT_MUTED,
        font=FONT_BODY,
        wraplength=940,
    ).pack(fill=tk.X, padx=14, pady=(14, 8))

    table_container = tk.Frame(
        content,
        bg=PANEL_BG,
        bd=1,
        relief=tk.SOLID,
        highlightthickness=1,
        highlightbackground=BORDER_COLOR,
    )
    table_container.pack(fill=tk.BOTH, expand=True, padx=14, pady=(0, 10))

    header = tk.Frame(table_container, bg="#eef2f9")
    header.pack(fill=tk.X)
    tk.Label(header, text="Use", width=6, bg="#eef2f9", fg=TEXT_PRIMARY, font=FONT_SECTION).pack(side=tk.LEFT)
    tk.Label(header, text="Column", width=60, anchor="w", bg="#eef2f9", fg=TEXT_PRIMARY, font=FONT_SECTION).pack(side=tk.LEFT)
    tk.Label(header, text="Class", width=20, anchor="w", bg="#eef2f9", fg=TEXT_PRIMARY, font=FONT_SECTION).pack(side=tk.LEFT)

    canvas = tk.Canvas(table_container, bg=PANEL_BG, highlightthickness=0)
    scrollbar = tk.Scrollbar(table_container, orient="vertical", command=canvas.yview)
    rows_frame = tk.Frame(canvas, bg=PANEL_BG)

    rows_frame.bind("<Configure>", lambda event: canvas.configure(scrollregion=canvas.bbox("all")))
    canvas.create_window((0, 0), window=rows_frame, anchor="nw")
    canvas.configure(yscrollcommand=scrollbar.set)

    canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
    scrollbar.pack(side=tk.RIGHT, fill=tk.Y)

    row_vars = {}
    for idx, col in enumerate(editable_columns):
        row_bg = "#fbfdff" if idx % 2 == 0 else "#f4f7fc"
        row_frame = tk.Frame(rows_frame, bg=row_bg)
        row_frame.pack(fill=tk.X)

        use_var = tk.BooleanVar(value=True)
        class_var = tk.StringVar(value=inferred_class_map.get(col, "Unknown"))
        row_vars[col] = (use_var, class_var)

        tk.Checkbutton(
            row_frame,
            variable=use_var,
            bg=row_bg,
            fg=TEXT_PRIMARY,
            activebackground=row_bg,
            activeforeground=TEXT_PRIMARY,
            selectcolor="#dce8fb",
            relief=tk.FLAT,
            highlightthickness=0,
            bd=0,
        ).pack(side=tk.LEFT, padx=(10, 10))
        tk.Label(row_frame, text=str(col), width=60, anchor="w", bg=row_bg, fg=TEXT_PRIMARY, font=FONT_SMALL).pack(
            side=tk.LEFT,
            padx=(0, 8),
        )
        class_entry = tk.Entry(
            row_frame,
            textvariable=class_var,
            width=22,
            font=FONT_SMALL,
            relief=tk.FLAT,
            bd=1,
            highlightthickness=1,
            highlightbackground=BORDER_COLOR,
            highlightcolor=ACCENT_COLOR,
            bg="#ffffff",
            fg=TEXT_PRIMARY,
            insertbackground=TEXT_PRIMARY,
        )
        class_entry.pack(side=tk.LEFT, pady=2)

    button_row = tk.Frame(content, bg=PANEL_BG)
    button_row.pack(fill=tk.X, padx=14, pady=(0, 14))

    def on_apply():
        selected_cols = []
        edited_map = dict(inferred_class_map)

        for col in editable_columns:
            use_var, class_var = row_vars[col]
            if use_var.get():
                selected_cols.append(col)
                edited_class = class_var.get().strip() or "Unknown"
                edited_map[col] = edited_class
            else:
                edited_map.pop(col, None)

        for col in remaining_columns:
            selected_cols.append(col)
            edited_map[col] = inferred_class_map.get(col, "Unknown")

        deduped_cols = []
        seen = set()
        for col in selected_cols:
            if col not in seen:
                seen.add(col)
                deduped_cols.append(col)

        if not deduped_cols:
            messagebox.showerror("Schema Preview", "Select at least one measurement column.", parent=dialog)
            return

        result["approved"] = True
        result["measurement_columns"] = deduped_cols
        result["column_to_class"] = edited_map
        dialog.destroy()

    def on_cancel():
        dialog.destroy()

    create_styled_button(button_row, text="Cancel", command=on_cancel, width=14, variant="secondary").pack(
        side=tk.RIGHT,
        padx=(8, 0),
    )
    create_styled_button(button_row, text="Apply Schema", command=on_apply, width=14, variant="primary").pack(side=tk.RIGHT)

    dialog.wait_window()
    return result

def clear_lipid_checkboxes():
    global lipid_checkboxes
    for widget in lipid_checkbox_frame.winfo_children():
        widget.destroy()
    lipid_checkboxes.clear()


def populate_lipid_checkboxes(lipids):
    for lipid in lipids:
        var = tk.BooleanVar(value=True)
        lipid_checkboxes[lipid] = var
        checkbox = tk.Checkbutton(
            lipid_checkbox_frame,
            text=lipid,
            variable=var,
            font=FONT_CHECKBOX,
            fg=TEXT_PRIMARY,
            activeforeground=ACCENT_HOVER,
            bg=SECTION_BG,
            anchor="w",
            activebackground=SECTION_BG,
            selectcolor="#dbe8fc",
            relief=tk.FLAT,
            highlightthickness=0,
            bd=0,
            padx=10,
            pady=6,
        )
        checkbox.pack(fill=tk.X, padx=2, pady=1)


def load_csv():
    global dataset, measurement_columns, column_to_lipid_class, plot_customization, plot_customization_history

    file_path = filedialog.askopenfilename(title="Select CSV file", filetypes=[("CSV files", "*.csv")])
    if not file_path:
        return

    profile = import_profile if isinstance(import_profile, dict) else get_default_import_profile()
    delimiter = profile.get("delimiter", ",")
    decimal = profile.get("decimal", ".")

    try:
        raw_df = pd.read_csv(file_path, sep=delimiter, decimal=decimal)
    except Exception as exc:
        messagebox.showerror(
            "Error",
            "Could not read CSV file.\n\n"
            f"Parser delimiter: {delimiter!r}\n"
            f"Parser decimal: {decimal!r}\n\n"
            f"{exc}",
        )
        return

    if raw_df.empty:
        messagebox.showerror("Error", "CSV loaded but contained no rows.")
        return

    user_hint = get_schema_hint_text()
    llm_enabled = use_llm_var is not None and use_llm_var.get()
    if not llm_enabled:
        messagebox.showerror("LLM Required", "LLM schema inference is required for this workflow.")
        return

    llm_provider = resolve_llm_provider()

    try:
        cache_key = get_schema_cache_key(raw_df.columns.tolist(), user_hint, llm_provider, profile)
        cached_schema = schema_cache.get(cache_key)
        raw_schema, normalized_df, inferred_cols, inferred_class_map = infer_and_apply_schema_with_chat(
            raw_df,
            user_hint,
            profile,
            application,
            initial_schema=cached_schema,
        )
        schema_cache[cache_key] = raw_schema

        schema_source = f"LLM ({llm_provider})"
    except Exception as llm_exc:
        messagebox.showerror(
            "LLM Schema Error",
            "LLM schema inference failed. This workflow requires LLM inference.\n\n"
            f"{llm_exc}",
        )
        return

    preview_limit = int(profile.get("preview_max_columns", 200))
    preview_result = show_schema_preview_dialog(
        application,
        inferred_cols,
        inferred_class_map,
        preview_limit=preview_limit,
    )

    if not preview_result.get("approved"):
        if schema_status_var is not None:
            schema_status_var.set("Schema: load canceled")
        return

    inferred_cols = preview_result["measurement_columns"]
    inferred_class_map = preview_result["column_to_class"]

    dataset = normalized_df
    measurement_columns = inferred_cols
    column_to_lipid_class = inferred_class_map

    lipids = sorted({column_to_lipid_class.get(col, "Unknown") for col in measurement_columns})
    if not lipids:
        messagebox.showerror("Error", "No lipid classes were inferred from the CSV.")
        return

    clear_lipid_checkboxes()
    populate_lipid_checkboxes(lipids)

    plot_customization = {}
    plot_customization_history.clear()
    viz_change_log.clear()
    _refresh_applied_changes_display()
    if undo_viz_button is not None:
        set_button_enabled(undo_viz_button, enabled=False, variant="secondary")
    if apply_viz_button is not None:
        set_button_enabled(apply_viz_button, enabled=False, variant="primary")

    set_button_enabled(plot_button, enabled=True, variant="primary")
    if schema_status_var is not None:
        schema_status_var.set(f"Schema: {schema_source} ({len(measurement_columns)} columns)")


def plot_averages():
    global dataset, bar_chart_frame, plot_customization

    if not plot_customization:
        plot_customization = get_default_plot_customization()

    if dataset is None:
        messagebox.showerror("Error", "Load a CSV first.")
        return

    if not measurement_columns:
        messagebox.showerror("Error", "No measurement columns are available.")
        return

    df = dataset

    lipid_groups = {}
    for col in measurement_columns:
        if col not in df.columns:
            continue
        lipid_class = column_to_lipid_class.get(col, get_lipid_class(col) or "Unknown")
        lipid_groups.setdefault(lipid_class, []).append(col)

    selected_lipids = [lipid for lipid, var in lipid_checkboxes.items() if var.get()]
    if not selected_lipids:
        messagebox.showerror("Error", "Select at least one lipid to display.")
        return

    lipid_totals = {}
    for lipid in selected_lipids:
        cols = lipid_groups.get(lipid, [])
        if cols:
            lipid_totals[lipid] = df[cols].mean().sum()
        else:
            lipid_totals[lipid] = 0

    selected_lipids = sorted(selected_lipids, key=lambda lipid: lipid_totals[lipid], reverse=True)

    fig = Figure(figsize=(4, 6))
    ax = fig.add_subplot(111)

    bottom = 0
    bars = []

    try:
        cmap = plt.get_cmap(plot_customization.get("colormap", "tab20"))
    except Exception:
        cmap = plt.get_cmap("tab20")
    colors = cmap(np.arange(len(selected_lipids)))
    color_overrides = plot_customization.get("color_overrides", {})

    for lipid, color in zip(selected_lipids, colors):
        cols = lipid_groups.get(lipid, [])
        if not cols:
            continue

        species_means = df[cols].mean()
        total_value = species_means.sum()

        bar = ax.bar(
            [0],
            total_value,
            bottom=bottom,
            label=lipid,
            color=color_overrides.get(lipid, color),
            picker=50,
        )

        rect = bar[0]
        rect.lipid_class = lipid
        rect.avg_data = species_means
        bars.append(rect)
        bottom += total_value

    if not bars:
        messagebox.showerror("Error", "No plottable data was found for the selected lipids.")
        return

    ax.set_xticks([0])
    ax.set_xticklabels([plot_customization.get("xlabel", "All Samples")])
    ax.set_ylabel(plot_customization.get("ylabel", "Average lipid abundance"))
    ax.set_title(plot_customization.get("title", "Lipid class composition"))
    ax.legend(title=plot_customization.get("legend_title", "Lipid class"), bbox_to_anchor=(1.05, 1), loc="upper left")
    fig.tight_layout(rect=[0, 0, 0.85, 1])

    for widget in bar_chart_frame.winfo_children():
        widget.destroy()

    canvas = FigureCanvasTkAgg(fig, master=bar_chart_frame)

    def on_canvas_click(event):
        if event.inaxes != ax or event.xdata is None or event.ydata is None:
            return

        y_pos = event.ydata
        cumulative = 0
        for bar_rect in bars:
            bar_height = bar_rect.get_height()
            if cumulative <= y_pos <= cumulative + bar_height:
                show_heatmap(bar_rect.lipid_class, bar_rect.avg_data)
                break
            cumulative += bar_height

    canvas.mpl_connect("button_press_event", on_canvas_click)
    canvas.draw()
    canvas_widget = canvas.get_tk_widget()
    canvas_widget.config(cursor="hand2")
    canvas_widget.pack(fill=tk.BOTH, expand=True)

    if apply_viz_button is not None:
        set_button_enabled(apply_viz_button, enabled=True, variant="primary")

def show_heatmap(lipid_class, species_data):
    global pie_chart_container

    for widget in pie_chart_container.winfo_children():
        widget.destroy()

    button_frame = tk.Frame(pie_chart_container, bg=PANEL_BG)
    button_frame.pack(side=tk.TOP, fill=tk.X, padx=8, pady=8)

    close_btn = create_styled_button(
        button_frame,
        text="Close",
        command=close_heatmap,
        width=10,
        variant="secondary",
    )
    close_btn.pack(side=tk.RIGHT)

    species_data = species_data.sort_values(ascending=False)
    labels = species_data.index.tolist()
    values = species_data.values
    data_2d = values.reshape(-1, 1)

    n_species = len(labels)
    fig_height = max(6, n_species * 0.35)

    scroll_container = tk.Frame(pie_chart_container, bg=PANEL_BG)
    scroll_container.pack(fill=tk.BOTH, expand=True)

    heatmap_canvas = tk.Canvas(scroll_container, bg=PANEL_BG, highlightthickness=0)
    heatmap_scrollbar = tk.Scrollbar(scroll_container, orient="vertical", command=heatmap_canvas.yview)
    scrollable_heatmap_frame = tk.Frame(heatmap_canvas, bg=PANEL_BG)

    scrollable_heatmap_frame.bind(
        "<Configure>",
        lambda event: heatmap_canvas.configure(scrollregion=heatmap_canvas.bbox("all")),
    )

    heatmap_canvas.create_window((0, 0), window=scrollable_heatmap_frame, anchor="nw")
    heatmap_canvas.configure(yscrollcommand=heatmap_scrollbar.set)

    heatmap_scrollbar.pack(side=tk.RIGHT, fill=tk.Y)
    heatmap_canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

    fig = Figure(figsize=(6, fig_height))
    ax = fig.add_subplot(111)
    im = ax.imshow(data_2d, aspect="auto", cmap="YlOrRd", vmin=0)

    ax.set_yticks(np.arange(n_species))
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xticks([0])
    ax.set_xticklabels(["Abundance"], fontsize=10)

    for i in range(n_species):
        value = data_2d[i, 0]
        text_color = "white" if value > data_2d.max() * 0.5 else "black"
        ax.text(0, i, f"{value:.3f}", ha="center", va="center", color=text_color, fontsize=9, fontweight="bold")

    cbar = fig.colorbar(im, ax=ax, label="Abundance", pad=0.02)
    cbar.ax.tick_params(labelsize=8)
    ax.set_title(f"Species Breakdown: {lipid_class}", fontsize=12, fontweight="bold", pad=10)
    fig.tight_layout()

    mpl_canvas = FigureCanvasTkAgg(fig, master=scrollable_heatmap_frame)
    mpl_canvas.draw()
    mpl_canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

    def on_heatmap_mousewheel(event):
        heatmap_canvas.yview_scroll(int(-1 * (event.delta / 120)), "units")

    def bind_heatmap_mousewheel(_event):
        heatmap_canvas.bind_all("<MouseWheel>", on_heatmap_mousewheel)

    def unbind_heatmap_mousewheel(_event):
        heatmap_canvas.unbind_all("<MouseWheel>")

    heatmap_canvas.bind("<Enter>", bind_heatmap_mousewheel)
    heatmap_canvas.bind("<Leave>", unbind_heatmap_mousewheel)

    pie_chart_container.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, padx=(12, 0))


def close_heatmap():
    global pie_chart_container

    pie_chart_container.pack_forget()
    for widget in pie_chart_container.winfo_children():
        widget.destroy()


def _refresh_applied_changes_display():
    if applied_changes_text is None:
        return
    applied_changes_text.configure(state=tk.NORMAL)
    applied_changes_text.delete("1.0", tk.END)
    for i, entry in enumerate(viz_change_log, 1):
        applied_changes_text.insert(tk.END, f"{i}. {entry}\n")
    applied_changes_text.configure(state=tk.DISABLED)
    applied_changes_text.see(tk.END)


def apply_viz_change():
    global plot_customization, plot_customization_history

    if dataset is None:
        messagebox.showerror("No Plot", "Plot a chart first before requesting changes.")
        return

    request_text = viz_request_text.get("1.0", tk.END).strip()
    if not request_text:
        messagebox.showerror("Empty Request", "Describe the change you want to make.")
        return

    if not plot_customization:
        plot_customization.update(get_default_plot_customization())

    lipid_classes = sorted({column_to_lipid_class.get(col, "Unknown") for col in measurement_columns})
    prompt = build_viz_change_prompt(plot_customization, lipid_classes, request_text)

    try:
        raw_response = call_gemini_schema(
            prompt,
            system_instruction="You are a chart customization assistant. Return strict JSON only. No markdown.",
        )
        changes = extract_json_object(raw_response)
    except Exception as exc:
        messagebox.showerror("LLM Error", f"Could not get visualization changes from Gemini.\n\n{exc}")
        return

    if not isinstance(changes, dict):
        messagebox.showerror("LLM Error", "Gemini returned an unexpected response format.")
        return

    # Push deep copy of current state for undo
    snapshot = dict(plot_customization)
    snapshot["color_overrides"] = dict(plot_customization.get("color_overrides", {}))
    plot_customization_history.append(snapshot)

    # Merge string fields
    for key in ("title", "ylabel", "xlabel", "legend_title", "colormap"):
        if key in changes:
            value = str(changes[key]).strip()
            if value:
                plot_customization[key] = value

    # Merge color_overrides incrementally
    if "color_overrides" in changes and isinstance(changes["color_overrides"], dict):
        overrides = dict(plot_customization.get("color_overrides", {}))
        for cls, color in changes["color_overrides"].items():
            overrides[str(cls)] = str(color)
        plot_customization["color_overrides"] = overrides

    viz_change_log.append(request_text)
    _refresh_applied_changes_display()

    if undo_viz_button is not None:
        set_button_enabled(undo_viz_button, enabled=True, variant="secondary")

    plot_averages()


def undo_viz_change():
    global plot_customization

    if not plot_customization_history:
        return

    plot_customization = plot_customization_history.pop()
    if viz_change_log:
        viz_change_log.pop()
    _refresh_applied_changes_display()

    if not plot_customization_history and undo_viz_button is not None:
        set_button_enabled(undo_viz_button, enabled=False, variant="secondary")

    plot_averages()


initialize_import_profile()

application = tk.Tk()
application.title("Data Visualization Tool")
application.geometry("1790x950")
application.resizable(False, False)
application.configure(bg=APP_BG)

main_container = tk.Frame(application, bg=APP_BG)
main_container.pack(fill=tk.BOTH, expand=True, padx=16, pady=16)

control_panel = tk.Frame(
    main_container,
    bg=PANEL_BG,
    width=340,
    bd=1,
    relief=tk.SOLID,
    highlightthickness=1,
    highlightbackground=BORDER_COLOR,
)
control_panel.pack(side=tk.LEFT, fill=tk.Y, padx=(0, 14))
control_panel.pack_propagate(False)

header_frame = tk.Frame(control_panel, bg=PANEL_BG)
header_frame.pack(fill=tk.X, padx=14, pady=(14, 10))
tk.Label(
    header_frame,
    text="Lipid Visualization",
    font=FONT_TITLE,
    fg=TEXT_PRIMARY,
    bg=PANEL_BG,
    anchor="w",
).pack(fill=tk.X)
tk.Label(
    header_frame,
    text="Load a CSV, validate inferred schema, and explore lipid class composition.",
    font=FONT_SMALL,
    fg=TEXT_MUTED,
    bg=PANEL_BG,
    anchor="w",
    justify="left",
    wraplength=300,
).pack(fill=tk.X, pady=(4, 0))

load_section = tk.Frame(
    control_panel,
    bg=SECTION_BG,
    bd=1,
    relief=tk.SOLID,
    highlightthickness=1,
    highlightbackground=BORDER_COLOR,
)
load_section.pack(fill=tk.X, padx=14, pady=(0, 10))
create_styled_button(
    load_section,
    text="Load CSV",
    command=load_csv,
    width=24,
    height=2,
    variant="primary",
).pack(fill=tk.X, padx=12, pady=12)

use_llm_var = tk.BooleanVar(value=True)
schema_section = tk.Frame(
    control_panel,
    bg=SECTION_BG,
    bd=1,
    relief=tk.SOLID,
    highlightthickness=1,
    highlightbackground=BORDER_COLOR,
)
schema_section.pack(fill=tk.X, padx=14, pady=(0, 10))

tk.Checkbutton(
    schema_section,
    text="Use Gemini schema inference (required)",
    variable=use_llm_var,
    font=FONT_BODY,
    fg=TEXT_PRIMARY,
    activeforeground=TEXT_PRIMARY,
    bg=SECTION_BG,
    activebackground=SECTION_BG,
    selectcolor="#dce8fb",
    anchor="w",
    justify="left",
    state=tk.DISABLED,
).pack(fill=tk.X, padx=12, pady=(12, 6))

tk.Label(
    schema_section,
    text="Describe CSV format / assumptions (optional):",
    font=FONT_SECTION,
    fg=TEXT_PRIMARY,
    bg=SECTION_BG,
    anchor="w",
    justify="left",
).pack(fill=tk.X, padx=12, pady=(0, 4))

schema_hint_text = tk.Text(schema_section, height=5, wrap=tk.WORD, font=FONT_BODY)
style_text_widget(schema_hint_text)
schema_hint_text.pack(fill=tk.X, padx=12, pady=(0, 8))

schema_status_var = tk.StringVar(value="Schema: waiting for CSV")
tk.Label(
    schema_section,
    textvariable=schema_status_var,
    font=FONT_SMALL,
    fg=TEXT_MUTED,
    bg=SECTION_BG,
    anchor="w",
    justify="left",
).pack(fill=tk.X, padx=12, pady=(0, 12))

lipid_section = tk.Frame(
    control_panel,
    bg=SECTION_BG,
    bd=1,
    relief=tk.SOLID,
    highlightthickness=1,
    highlightbackground=BORDER_COLOR,
    height=150,
)
lipid_section.pack_propagate(False)
lipid_section.pack(fill=tk.X, padx=14, pady=(0, 10))

tk.Label(
    lipid_section,
    text="Select Lipids to Display:",
    font=FONT_SECTION,
    fg=TEXT_PRIMARY,
    bg=SECTION_BG,
    anchor="w",
).pack(fill=tk.X, padx=12, pady=(12, 6))

checkbox_outer_frame = tk.Frame(lipid_section, bg=SECTION_BG)
checkbox_outer_frame.pack(fill=tk.BOTH, expand=True, padx=8, pady=(0, 10))

canvas = tk.Canvas(checkbox_outer_frame, bg=SECTION_BG, highlightthickness=0)
scrollbar = tk.Scrollbar(checkbox_outer_frame, orient="vertical", command=canvas.yview)
scrollable_frame = tk.Frame(canvas, bg=SECTION_BG)

scrollable_frame.bind("<Configure>", lambda event: canvas.configure(scrollregion=canvas.bbox("all")))
canvas.create_window((0, 0), window=scrollable_frame, anchor="nw")
canvas.configure(yscrollcommand=scrollbar.set)


def on_mousewheel(event):
    canvas.yview_scroll(int(-1 * (event.delta / 120)), "units")


def bind_mousewheel(_event):
    canvas.bind_all("<MouseWheel>", on_mousewheel)


def unbind_mousewheel(_event):
    canvas.unbind_all("<MouseWheel>")


canvas.bind("<Enter>", bind_mousewheel)
canvas.bind("<Leave>", unbind_mousewheel)

canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
scrollbar.pack(side=tk.RIGHT, fill=tk.Y)

lipid_checkbox_frame = scrollable_frame

plot_button = create_styled_button(
    control_panel,
    text="Plot",
    command=plot_averages,
    width=24,
    height=2,
    variant="primary",
    state=tk.DISABLED,
)
plot_button.pack(fill=tk.X, padx=14, pady=(0, 8))

viz_section = tk.Frame(
    control_panel,
    bg=SECTION_BG,
    bd=1,
    relief=tk.SOLID,
    highlightthickness=1,
    highlightbackground=BORDER_COLOR,
)
viz_section.pack(fill=tk.X, padx=14, pady=(0, 14))

tk.Label(
    viz_section,
    text="Chart Editor",
    font=FONT_SECTION,
    fg="#4a9ede",
    bg=SECTION_BG,
    anchor="w",
).pack(fill=tk.X, padx=12, pady=(10, 6))

tk.Label(
    viz_section,
    text="Applied Changes:",
    font=FONT_SMALL,
    fg=TEXT_MUTED,
    bg=SECTION_BG,
    anchor="w",
).pack(fill=tk.X, padx=12)

applied_changes_text = tk.Text(viz_section, height=3, wrap=tk.WORD, font=FONT_SMALL, state=tk.DISABLED)
applied_changes_text.configure(
    bg="#f0f4f8",
    fg=TEXT_MUTED,
    relief=tk.FLAT,
    bd=1,
    padx=6,
    pady=4,
    highlightthickness=1,
    highlightbackground=BORDER_COLOR,
)
applied_changes_text.pack(fill=tk.X, padx=12, pady=(2, 8))

tk.Label(
    viz_section,
    text="Suggestions:",
    font=FONT_SMALL,
    fg=TEXT_MUTED,
    bg=SECTION_BG,
    anchor="w",
).pack(fill=tk.X, padx=12)

viz_suggestions_frame = tk.Frame(viz_section, bg=SECTION_BG)
viz_suggestions_frame.pack(fill=tk.X, padx=12, pady=(2, 6))

chip_canvas = tk.Canvas(viz_suggestions_frame, bg=SECTION_BG, highlightthickness=0, height=32)
chip_scrollbar = tk.Scrollbar(viz_suggestions_frame, orient="horizontal", command=chip_canvas.xview)
chip_frame = tk.Frame(chip_canvas, bg=SECTION_BG)

chip_frame.bind("<Configure>", lambda e: chip_canvas.configure(scrollregion=chip_canvas.bbox("all")))
chip_canvas.create_window((0, 0), window=chip_frame, anchor="nw")
chip_canvas.configure(xscrollcommand=chip_scrollbar.set)

chip_canvas.pack(side=tk.TOP, fill=tk.X)
chip_scrollbar.pack(side=tk.TOP, fill=tk.X)


def _suggest(text):
    viz_request_text.delete("1.0", tk.END)
    viz_request_text.insert("1.0", text)
    viz_request_text.focus()
    viz_request_text.mark_set(tk.INSERT, tk.END)


def _chip_scroll(event):
    chip_canvas.xview_scroll(int(-1 * (event.delta / 120)), "units")


chip_canvas.bind("<Enter>", lambda e: chip_canvas.bind_all("<MouseWheel>", _chip_scroll))
chip_canvas.bind("<Leave>", lambda e: chip_canvas.unbind_all("<MouseWheel>"))

for _label, _text in [
    ("Set Title", "Change the chart title to: "),
    ("Color Palette", "Change the color palette to a "),
    ("Set Y-axis", "Change the y-axis label to: "),
    ("Set X-axis", "Change the x-axis label to: "),
    ("Warm Colors", "Switch to a warm palette using reds, oranges, and yellows"),
    ("Cool Colors", "Switch to a cool palette using blues, teals, and purples"),
]:
    tk.Button(
        chip_frame,
        text=_label,
        command=lambda t=_text: _suggest(t),
        font=FONT_SMALL,
        bg="#e8edf4",
        fg=TEXT_PRIMARY,
        activebackground="#d8e4f0",
        activeforeground=TEXT_PRIMARY,
        relief=tk.FLAT,
        bd=0,
        padx=8,
        pady=3,
        cursor="hand2",
    ).pack(side=tk.LEFT, padx=(0, 4))

viz_request_text = tk.Text(viz_section, height=3, wrap=tk.WORD, font=FONT_BODY)
style_text_widget(viz_request_text)
viz_request_text.pack(fill=tk.X, padx=12, pady=(0, 8))

viz_button_row = tk.Frame(viz_section, bg=SECTION_BG)
viz_button_row.pack(fill=tk.X, padx=12, pady=(0, 10))

apply_viz_button = create_styled_button(
    viz_button_row,
    text="Apply Change",
    command=apply_viz_change,
    width=14,
    variant="primary",
    state=tk.DISABLED,
)
apply_viz_button.pack(side=tk.LEFT)

undo_viz_button = create_styled_button(
    viz_button_row,
    text="Undo",
    command=undo_viz_change,
    width=8,
    variant="secondary",
    state=tk.DISABLED,
)
undo_viz_button.pack(side=tk.LEFT, padx=(8, 0))

plots_container = tk.Frame(main_container, bg=APP_BG)
plots_container.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)

bar_chart_frame = tk.Frame(
    plots_container,
    bg=PANEL_BG,
    bd=1,
    relief=tk.SOLID,
    highlightthickness=1,
    highlightbackground=BORDER_COLOR,
)
bar_chart_frame.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

pie_chart_container = tk.Frame(
    plots_container,
    bg=PANEL_BG,
    bd=1,
    relief=tk.SOLID,
    highlightthickness=1,
    highlightbackground=BORDER_COLOR,
)

if profile_init_warning:
    application.after(200, lambda: messagebox.showwarning("Import Profile Warning", profile_init_warning))

application.mainloop()
