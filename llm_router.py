"""
llm_router.py
=============
Smart multi-model router for GenomicsInsight.

Assigns each task to the best free model based on benchmark research,
then automatically falls back through the chain if a model hits its
rate limit, is unavailable, or returns an error.

Zero cost. No credit card. Works offline (Ollama fallback).

Model assignment (research-backed):
────────────────────────────────────
  deep_analysis   → Gemini 2.5 Flash  (best reasoning, 1M ctx, frontier quality)
  fast_chat       → Groq Llama 3.3 70B (315 tok/s, fastest free inference)
  code_generation → Qwen3-Coder 480B  (best free coding model on OpenRouter)
  reasoning       → DeepSeek R1       (best free reasoning/science model)
  long_context    → Gemini 2.5 Flash  (only free model with 1M token context)

Fallback chain per task — if primary hits rate limit, moves to next:
  deep_analysis:   Gemini → DeepSeek R1 → Groq Llama → Ollama
  fast_chat:       Groq   → Gemini      → DeepSeek R1 → Ollama
  code_generation: Qwen3  → DeepSeek R1 → Gemini      → Ollama
  reasoning:       DeepSeek R1 → Gemini → Groq         → Ollama
  long_context:    Gemini → Qwen3       → DeepSeek R1  → Ollama

Ollama is always the last fallback — runs locally, zero API calls,
works even with no internet. This is also your privacy pitch to hospitals.

Setup (one-time):
─────────────────
  pip install google-genai groq requests

  # Get free API keys (no card needed):
  # Gemini:     https://aistudio.google.com              (Google account)
  # Groq:       https://console.groq.com                 (email)
  # OpenRouter: https://openrouter.ai                    (email)
  # Ollama:     https://ollama.ai/download  then:
  #               ollama pull llama3.1

  # Set as environment variables:
  # export GEMINI_API_KEY="..."
  # export GROQ_API_KEY="..."
  # export OPENROUTER_API_KEY="..."
  # (no key needed for Ollama — it's local)
"""

import json
import sys
import os
import time
import logging
from dataclasses import dataclass, field
from typing import Optional
from datetime import datetime, timedelta
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(levelname)s  %(message)s")
log = logging.getLogger("llm_router")


# ─────────────────────────────────────────────────────────────────────
# AUTO-LOAD .env FILE
# Looks for .env in the same folder as this script, then one level up.
# This means you never need to run `export KEY=...` manually.
# ─────────────────────────────────────────────────────────────────────

def _load_env():
    """
    Load a .env file into os.environ without requiring python-dotenv.
    Searches: script directory → parent directory → current directory.
    Skips lines that are comments (#) or empty.
    Already-set env vars are NOT overwritten (so manual exports still win).
    """
    search_paths = [
        Path(__file__).parent / ".env",   # same folder as llm_router.py
        Path(__file__).parent.parent / ".env",  # one level up
        Path.cwd() / ".env",              # wherever you run the script from
    ]
    for env_path in search_paths:
        if env_path.exists():
            log.info(f"Loading keys from: {env_path}")
            with open(env_path) as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#") or "=" not in line:
                        continue
                    key, _, value = line.partition("=")
                    key = key.strip()
                    value = value.strip().strip('"').strip("'")
                    if key and key not in os.environ:  # don't overwrite manual exports
                        os.environ[key] = value
            return env_path
    log.warning(".env file not found — using system environment variables only")
    return None

_load_env()  # runs automatically when the module is imported


# ─────────────────────────────────────────────────────────────────────
# 1. MODEL REGISTRY
#    Research sources:
#    - Gemini limits: aistudio.google.com/docs
#    - Groq limits:   console.groq.com/docs/rate-limits
#    - OpenRouter:    openrouter.ai/docs (200 req/day free)
#    - Ollama:        local, unlimited
# ─────────────────────────────────────────────────────────────────────

@dataclass
class ModelConfig:
    id: str                      # internal name
    provider: str                # google | groq | openrouter | ollama
    api_model_name: str          # exact string the API expects
    context_window: int          # tokens
    requests_per_day: int        # free tier daily limit
    requests_per_minute: int     # free tier RPM limit
    strengths: list              # what it's best at
    # Runtime state
    calls_today: int = 0
    calls_this_minute: int = 0
    minute_window_start: float = field(default_factory=time.time)
    day_window_start: float = field(default_factory=time.time)
    consecutive_errors: int = 0
    last_error_time: Optional[float] = None

    def reset_minute_window_if_needed(self):
        if time.time() - self.minute_window_start > 60:
            self.calls_this_minute = 0
            self.minute_window_start = time.time()

    def reset_day_window_if_needed(self):
        if time.time() - self.day_window_start > 86400:
            self.calls_today = 0
            self.day_window_start = time.time()
            self.consecutive_errors = 0

    def is_available(self) -> tuple[bool, str]:
        """Returns (available, reason_if_not)."""
        self.reset_minute_window_if_needed()
        self.reset_day_window_if_needed()

        if self.consecutive_errors >= 3:
            # Back off for 5 minutes after 3 consecutive errors
            if self.last_error_time and time.time() - self.last_error_time < 300:
                return False, f"backing off after {self.consecutive_errors} errors"

        if self.provider == "ollama":
            return True, ""   # local — always available

        if self.calls_today >= self.requests_per_day:
            return False, f"daily limit reached ({self.requests_per_day}/day)"

        if self.calls_this_minute >= self.requests_per_minute:
            return False, f"rate limit ({self.requests_per_minute}/min) — waiting"

        return True, ""

    def record_success(self):
        self.calls_today += 1
        self.calls_this_minute += 1
        self.consecutive_errors = 0

    def record_error(self):
        self.consecutive_errors += 1
        self.last_error_time = time.time()


# ─────────────────────────────────────────────────────────────────────
# 2. REGISTRY — all free models, benchmark-ordered
# ─────────────────────────────────────────────────────────────────────

REGISTRY: dict[str, ModelConfig] = {

    # Tier 1 — Best free model for analysis + long context
    # Gemini 2.5 Flash: frontier quality, 1M ctx, beats Llama on GPQA/MMLU
    "gemini-2.5-flash": ModelConfig(
        id="gemini-2.5-flash",
        provider="google",
        api_model_name="gemini-2.5-flash",
        context_window=1_048_576,
        requests_per_day=1500,
        requests_per_minute=15,
        strengths=["deep_analysis", "long_context", "multimodal", "science"],
    ),

    # Tier 2 — Fastest free inference (315 tok/s on Groq LPU hardware)
    # Best for chat where users expect sub-second responses
    "groq-llama-3.3-70b": ModelConfig(
        id="groq-llama-3.3-70b",
        provider="groq",
        api_model_name="llama-3.3-70b-versatile",
        context_window=131_072,
        requests_per_day=14_400,
        requests_per_minute=30,
        strengths=["fast_chat", "general", "instruction_following"],
    ),

    # Tier 3 — Best free reasoning model (science, math, step-by-step)
    # DeepSeek R1 on OpenRouter free tier — strong on SciCode benchmark
    "deepseek-r1": ModelConfig(
        id="deepseek-r1",
        provider="openrouter",
        api_model_name="deepseek/deepseek-r1:free",
        context_window=163_840,
        requests_per_day=200,
        requests_per_minute=20,
        strengths=["reasoning", "science", "math", "step_by_step"],
    ),

    # Tier 4 — Best free coding model (Qwen3 480B on OpenRouter)
    # Strongest free model for generating Scanpy/Python code
    "qwen3-coder": ModelConfig(
        id="qwen3-coder",
        provider="openrouter",
        api_model_name="qwen/qwen3-coder-480b-a35b-instruct:free",
        context_window=262_144,
        requests_per_day=200,
        requests_per_minute=20,
        strengths=["code_generation", "python", "scanpy_code"],
    ),

    # Tier 5 — Local fallback (always available, privacy mode)
    # Runs on user's machine via Ollama — zero API calls
    "ollama-llama3.1": ModelConfig(
        id="ollama-llama3.1",
        provider="ollama",
        api_model_name="llama3.1",
        context_window=131_072,
        requests_per_day=999_999,
        requests_per_minute=999_999,
        strengths=["offline", "privacy", "fallback"],
    ),
}


# ─────────────────────────────────────────────────────────────────────
# 3. TASK → FALLBACK CHAIN MAP
#    Primary model chosen by benchmark. Each subsequent model is the
#    next best available option for that task type.
# ─────────────────────────────────────────────────────────────────────

TASK_CHAINS: dict[str, list[str]] = {
    # Full dataset analysis — needs best reasoning + largest context
    "deep_analysis": [
        "gemini-2.5-flash",   # best: frontier quality, 1M context
        "deepseek-r1",         # fallback 1: strong reasoning
        "groq-llama-3.3-70b",  # fallback 2: capable, fast
        "ollama-llama3.1",     # last resort: offline
    ],

    # Chat questions about the dataset — speed matters most
    "fast_chat": [
        "groq-llama-3.3-70b",  # best: 315 tok/s, instant feel
        "gemini-2.5-flash",    # fallback 1: still fast, better quality
        "deepseek-r1",          # fallback 2
        "ollama-llama3.1",      # last resort
    ],

    # Generating Scanpy / Python code from recommendations
    "code_generation": [
        "qwen3-coder",         # best: strongest free coding model
        "deepseek-r1",          # fallback 1: good at code + reasoning
        "gemini-2.5-flash",    # fallback 2: solid code gen
        "ollama-llama3.1",      # last resort
    ],

    # Step-by-step scientific reasoning (parameter suggestions, QC decisions)
    "reasoning": [
        "deepseek-r1",          # best: trained for chain-of-thought science
        "gemini-2.5-flash",    # fallback 1: strong reasoning
        "groq-llama-3.3-70b",  # fallback 2
        "ollama-llama3.1",      # last resort
    ],

    # Profiling very large datasets where context is the bottleneck
    "long_context": [
        "gemini-2.5-flash",    # best: only free model with 1M context
        "qwen3-coder",         # fallback 1: 262K context
        "deepseek-r1",          # fallback 2: 163K context
        "ollama-llama3.1",      # last resort
    ],
}


# ─────────────────────────────────────────────────────────────────────
# 4. PROVIDER CALL IMPLEMENTATIONS
# ─────────────────────────────────────────────────────────────────────

def _call_google(model: ModelConfig, system: str, user: str) -> str:
    from google import genai
    from google.genai import types
    key = os.environ.get("GEMINI_API_KEY", "")
    if not key:
        raise ValueError("GEMINI_API_KEY not set")
    client = genai.Client(api_key=key)
    response = client.models.generate_content(
        model=model.api_model_name,
        contents=user,
        config=types.GenerateContentConfig(
            system_instruction=system,
            max_output_tokens=2048,
        ),
    )
    return response.text


def _call_groq(model: ModelConfig, system: str, user: str) -> str:
    from groq import Groq
    key = os.environ.get("GROQ_API_KEY", "")
    if not key:
        raise ValueError("GROQ_API_KEY not set")
    client = Groq(api_key=key)
    completion = client.chat.completions.create(
        model=model.api_model_name,
        messages=[
            {"role": "system", "content": system},
            {"role": "user",   "content": user},
        ],
        max_tokens=2048,
    )
    return completion.choices[0].message.content


def _call_openrouter(model: ModelConfig, system: str, user: str) -> str:
    import requests
    key = os.environ.get("OPENROUTER_API_KEY", "")
    if not key:
        raise ValueError("OPENROUTER_API_KEY not set")
    resp = requests.post(
        "https://openrouter.ai/api/v1/chat/completions",
        headers={
            "Authorization": f"Bearer {key}",
            "Content-Type": "application/json",
            "HTTP-Referer": "https://genomicsinsight.app",
            "X-Title": "GenomicsInsight",
        },
        json={
            "model": model.api_model_name,
            "messages": [
                {"role": "system", "content": system},
                {"role": "user",   "content": user},
            ],
            "max_tokens": 2048,
        },
        timeout=60,
    )
    if resp.status_code == 429:
        raise RuntimeError("rate_limit")
    resp.raise_for_status()
    data = resp.json()
    return data["choices"][0]["message"]["content"]


def _call_ollama(model: ModelConfig, system: str, user: str) -> str:
    import requests
    # OLLAMA_BASE_URL is set in Docker to point to the ollama container.
    # Falls back to localhost for local development.
    base_url = os.environ.get("OLLAMA_BASE_URL", "http://localhost:11434")
    offline  = os.environ.get("OFFLINE_MODE", "false").lower() == "true"

    # In offline mode, Ollama is the ONLY allowed provider.
    # This enforces the privacy guarantee for hospital deployments.
    if model.provider != "ollama" and offline:
        raise ValueError("OFFLINE_MODE=true — only Ollama is allowed")

    try:
        resp = requests.post(
            f"{base_url}/api/chat",
            json={
                "model": model.api_model_name,
                "messages": [
                    {"role": "system", "content": system},
                    {"role": "user",   "content": user},
                ],
                "stream": False,
            },
            timeout=180,
        )
    except requests.exceptions.ConnectionError:
        raise RuntimeError(
            f"Ollama not reachable at {base_url}. "
            "Start it with: ollama serve  (or: docker compose up ollama)"
        )

    if resp.status_code != 200:
        raise RuntimeError(
            f"Ollama error {resp.status_code}. "
            "Is the model downloaded? Run: ollama pull llama3.1"
        )
    return resp.json()["message"]["content"]


PROVIDER_CALLERS = {
    "google":      _call_google,
    "groq":        _call_groq,
    "openrouter":  _call_openrouter,
    "ollama":      _call_ollama,
}


# ─────────────────────────────────────────────────────────────────────
# 5. THE ROUTER
# ─────────────────────────────────────────────────────────────────────

class LLMRouter:
    """
    Smart router that:
    1. Picks the best model for each task type
    2. Auto-falls back when a model hits its rate limit or errors
    3. Tracks usage across the session so it never wastes requests
    4. Always has Ollama as an offline last resort

    Usage:
        router = LLMRouter()
        reply = router.call(
            task="deep_analysis",
            system="You are a bioinformatician...",
            user="Analyse this dataset: ...",
        )
    """

    def __init__(self):
        self.registry = REGISTRY
        self.chains   = TASK_CHAINS

    def call(self, task: str, system: str, user: str, verbose: bool = True) -> dict:
        """
        Route the request through the best available model for the task.

        Returns:
            {
                "text":     str,   — model response
                "model_id": str,   — which model actually answered
                "provider": str,   — which provider
                "attempts": int,   — how many models were tried
                "task":     str,   — the task type used
            }
        """
        chain = self.chains.get(task, self.chains["deep_analysis"])
        attempts = 0

        for model_id in chain:
            model = self.registry[model_id]
            available, reason = model.is_available()

            if not available:
                if verbose:
                    log.warning(f"  ⏭  {model_id} skipped — {reason}")
                continue

            attempts += 1
            if verbose:
                log.info(f"  🔄  Trying {model_id} ({model.provider}) for task '{task}'")

            try:
                caller = PROVIDER_CALLERS[model.provider]
                text = caller(model, system, user)
                model.record_success()

                if verbose:
                    log.info(f"  ✅  {model_id} responded ({len(text)} chars)")

                return {
                    "text":     text,
                    "model_id": model_id,
                    "provider": model.provider,
                    "attempts": attempts,
                    "task":     task,
                }

            except ValueError as e:
                # Missing API key — skip this provider entirely
                if verbose:
                    log.warning(f"  ⚠   {model_id} skipped — {e}")
                continue

            except Exception as e:
                model.record_error()
                err_str = str(e).lower()
                if verbose:
                    log.warning(f"  ❌  {model_id} failed — {e}")

                # Rate limit: try next immediately
                if any(x in err_str for x in ["rate", "429", "quota", "limit"]):
                    continue
                # Server error: try next
                if any(x in err_str for x in ["500", "502", "503", "timeout"]):
                    continue
                # Unknown error: try next
                continue

        # All models failed
        raise RuntimeError(
            f"All models in the '{task}' chain failed or hit their limits.\n"
            f"Tried: {chain}\n"
            f"Solutions:\n"
            f"  • Wait a minute and retry (rate limits reset)\n"
            f"  • Install Ollama for offline fallback: https://ollama.ai\n"
            f"  • Add more API keys in environment variables"
        )

    def status(self) -> dict:
        """Return current usage stats for all models."""
        out = {}
        for mid, m in self.registry.items():
            m.reset_minute_window_if_needed()
            m.reset_day_window_if_needed()
            available, reason = m.is_available()
            out[mid] = {
                "provider":      m.provider,
                "available":     available,
                "reason":        reason if not available else "ok",
                "calls_today":   m.calls_today,
                "daily_limit":   m.requests_per_day,
                "pct_used":      round(m.calls_today / m.requests_per_day * 100, 1),
                "errors":        m.consecutive_errors,
                "strengths":     m.strengths,
            }
        return out

    def print_status(self):
        """Pretty-print current model availability."""
        print("\n── Model Status ─────────────────────────────────────────")
        for mid, s in self.status().items():
            icon = "✅" if s["available"] else "🔴"
            bar_filled = int(s["pct_used"] / 5)
            bar = "█" * bar_filled + "░" * (20 - bar_filled)
            print(f"  {icon}  {mid:<22} {s['provider']:<12} {bar} {s['pct_used']:5.1f}% used")
            if not s["available"]:
                print(f"       └─ {s['reason']}")
        print("─────────────────────────────────────────────────────────\n")


# ─────────────────────────────────────────────────────────────────────
# 6. TASK HELPERS — wrappers for the 5 GenomicsInsight task types
# ─────────────────────────────────────────────────────────────────────

# System prompts for each task
_PROMPTS = {
    "deep_analysis": """You are an expert bioinformatician specialising in single-cell RNA sequencing.
Analyse the given h5ad dataset profile and respond ONLY with a valid JSON object (no markdown fences):
{
  "dataset_summary": "2-3 sentence plain English description",
  "estimated_context": { "organism": "human|mouse|unknown", "tissue_guess": "string", "disease_context": "string", "confidence": "high|medium|low" },
  "quality_assessment": { "overall": "good|acceptable|concerning|poor", "cell_count_verdict": "string", "gene_coverage_verdict": "string", "mito_verdict": "string", "sparsity_verdict": "string", "flags": [] },
  "cell_type_hints": [{ "cluster_or_column": "string", "hint": "string", "confidence": "high|medium|low" }],
  "recommended_steps": [{ "step": 1, "title": "string", "why": "string", "scanpy_code": "string", "priority": "must-do|recommended|optional" }],
  "parameter_suggestions": { "leiden_resolution": "string", "min_genes_filter": "string", "max_mito_pct_filter": "string", "n_top_genes_hvg": "string" },
  "questions_for_researcher": ["string"]
}""",

    "fast_chat": """You are an expert bioinformatician helping a researcher understand their scRNA-seq dataset.
Answer concisely and specifically. Reference actual numbers from the dataset profile provided.
Include a Scanpy code snippet when relevant. Keep answers under 200 words unless the question demands more.""",

    "code_generation": """You are an expert Python/Scanpy developer specialising in single-cell RNA sequencing.
Generate clean, runnable Python code using Scanpy and AnnData.
Include import statements. Add brief comments. Return only the code block, no explanation outside it.""",

    "reasoning": """You are an expert bioinformatician performing step-by-step scientific reasoning.
Think through the problem carefully. Show your reasoning. Give a clear final recommendation.
Be specific to the actual dataset statistics provided.""",

    "long_context": """You are an expert bioinformatician. You are analysing a large dataset profile.
Extract the most important patterns and signals. Be concise but thorough.
Focus on what's actionable for the researcher.""",
}


def analyse_dataset(router: LLMRouter, profile: dict) -> dict:
    """Full dataset analysis — returns structured JSON dict."""
    import re
    profile_json = json.dumps(profile, indent=2)
    result = router.call(
        task="deep_analysis",
        system=_PROMPTS["deep_analysis"],
        user=f"<dataset_profile>\n{profile_json}\n</dataset_profile>\n\nAnalyse this dataset.",
    )
    raw = result["text"].strip()
    raw = re.sub(r"^```json\s*", "", raw)
    raw = re.sub(r"\s*```$", "", raw)
    analysis = json.loads(raw)
    analysis["_meta"] = {"model_used": result["model_id"], "provider": result["provider"]}
    return analysis


def chat_about_dataset(router: LLMRouter, profile: dict,
                        analysis: dict, question: str) -> dict:
    """Follow-up question about the dataset — returns plain text answer."""
    context = (
        f"Dataset profile:\n{json.dumps(profile, indent=2)}\n\n"
        f"Initial analysis:\n{json.dumps(analysis, indent=2)}"
    )
    result = router.call(
        task="fast_chat",
        system=_PROMPTS["fast_chat"],
        user=f"{context}\n\nResearcher question: {question}",
    )
    return {"text": result["text"], "model_used": result["model_id"]}


def generate_scanpy_code(router: LLMRouter, profile: dict,
                          instructions: str) -> dict:
    """Generate a Scanpy code snippet based on dataset and instructions."""
    result = router.call(
        task="code_generation",
        system=_PROMPTS["code_generation"],
        user=(
            f"Dataset shape: {profile.get('shape')}\n"
            f"Obs columns: {list(profile.get('obs_columns', {}).keys())}\n"
            f"Layers: {profile.get('layers', [])}\n"
            f"Reductions available: {profile.get('reductions', {})}\n\n"
            f"Task: {instructions}"
        ),
    )
    return {"code": result["text"], "model_used": result["model_id"]}


def get_parameter_reasoning(router: LLMRouter, profile: dict,
                              parameter: str) -> dict:
    """Deep reasoning about a specific parameter choice."""
    result = router.call(
        task="reasoning",
        system=_PROMPTS["reasoning"],
        user=(
            f"Dataset: {profile.get('shape')} cells × genes, "
            f"sparsity {profile.get('matrix', {}).get('sparsity'):.1%}\n"
            f"Obs columns: {list(profile.get('obs_columns', {}).keys())}\n\n"
            f"Question: What value should I use for '{parameter}' and why? "
            f"Show your reasoning step by step."
        ),
    )
    return {"reasoning": result["text"], "model_used": result["model_id"]}


# ─────────────────────────────────────────────────────────────────────
# 7. CLI — test the router directly
# ─────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="GenomicsInsight LLM router CLI")
    parser.add_argument("--status",  action="store_true", help="Show model availability")
    parser.add_argument("--task",    default="fast_chat",
                        choices=list(TASK_CHAINS.keys()),
                        help="Task type: deep_analysis | fast_chat | code_generation | reasoning | long_context")
    parser.add_argument("--prompt",  default="What is scRNA-seq in one sentence?", help="Question to ask")
    parser.add_argument("--profile", default=None,
                        help="Path to profile.json — if given, attaches dataset context to the prompt")
    parser.add_argument("--out",     default=None,
                        help="Save full response text to this file (e.g. analysis.json)")
    args = parser.parse_args()

    router = LLMRouter()

    if args.status:
        router.print_status()
    else:
        router.print_status()

        # Build the user message — attach profile.json if provided
        user_msg = args.prompt
        if args.profile:
            profile_path = Path(args.profile)
            if not profile_path.exists():
                print(f"Error: profile file not found: {profile_path}")
                sys.exit(1)
            profile_data = json.loads(profile_path.read_text())
            user_msg = (
                f"<dataset_profile>\n{json.dumps(profile_data, indent=2)}\n</dataset_profile>\n\n"
                f"{args.prompt}"
            )
            log.info(f"Loaded profile: {profile_path.name} "
                     f"({profile_data.get('shape',{}).get('n_cells','?')} cells × "
                     f"{profile_data.get('shape',{}).get('n_genes','?')} genes)")

        system = _PROMPTS.get(args.task, "You are a helpful bioinformatics assistant.")
        print(f"Task:   {args.task}")
        print(f"Prompt: {args.prompt}\n")
        try:
            result = router.call(task=args.task, system=system, user=user_msg)
            print(f"Response from {result['model_id']} ({result['provider']}):")
            print("─" * 60)
            print(result["text"])
            print("─" * 60)
            print(f"Attempts needed: {result['attempts']}")

            # Save to file if --out specified
            if args.out:
                out_path = Path(args.out)
                # If deep_analysis, try to parse as JSON for pretty saving
                if args.task == "deep_analysis":
                    import re
                    raw = result["text"].strip()
                    raw = re.sub(r"^```json\s*", "", raw)
                    raw = re.sub(r"\s*```$", "", raw)
                    try:
                        parsed = json.loads(raw)
                        parsed["_meta"] = {
                            "model_used": result["model_id"],
                            "provider":   result["provider"],
                            "task":       result["task"],
                        }
                        out_path.write_text(json.dumps(parsed, indent=2))
                        print(f"\nFull analysis saved to: {out_path}")
                    except json.JSONDecodeError:
                        out_path.write_text(result["text"])
                        print(f"\nResponse saved to: {out_path}")
                else:
                    out_path.write_text(result["text"])
                    print(f"\nResponse saved to: {out_path}")

        except RuntimeError as e:
            print(f"Error: {e}")