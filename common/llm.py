"""Single entry point for every Claude call in this repo.

All calls use ANTHROPIC_API_KEY from .env, so usage is billed to the
Console account and not to a claude.ai chat.

Cost rules built in:
  - Bulk, simple work uses the cheap model (BULK_MODEL).
  - Hard reasoning uses the stronger model (REASON_MODEL).
  - A long shared instruction is cached, so repeat calls reuse it.
  - Large jobs go through the Batch API (about half price, results within 24 h).
  - A hard cap on output tokens per call.
"""
import os
from anthropic import Anthropic
from dotenv import load_dotenv

load_dotenv()

BULK_MODEL = os.getenv("AMR_BULK_MODEL", "claude-haiku-5-5")
REASON_MODEL = os.getenv("AMR_REASON_MODEL", "claude-sonnet-5-5")
MAX_OUT = int(os.getenv("AMR_MAX_OUTPUT_TOKENS", "1024"))

_client = None


def client() -> Anthropic:
    global _client
    if _client is None:
        if not os.getenv("ANTHROPIC_API_KEY"):
            raise RuntimeError("ANTHROPIC_API_KEY is missing. Add it to .env")
        _client = Anthropic()
    return _client


def ask(prompt, system="", model=BULK_MODEL, max_tokens=MAX_OUT):
    """One call. The system text is cached so repeated calls cost less."""
    system_blocks = (
        [{"type": "text", "text": system, "cache_control": {"type": "ephemeral"}}]
        if system else []
    )
    r = client().messages.create(
        model=model,
        max_tokens=max_tokens,
        system=system_blocks,
        messages=[{"role": "user", "content": prompt}],
    )
    u = r.usage
    print(f"[tokens] in={u.input_tokens} out={u.output_tokens} model={model}")
    return r.content[0].text


def submit_batch(items, system="", model=BULK_MODEL, max_tokens=MAX_OUT):
    """items: list of (custom_id, prompt). Returns the batch id.
    Use this for anything over a few dozen calls."""
    system_blocks = (
        [{"type": "text", "text": system, "cache_control": {"type": "ephemeral"}}]
        if system else []
    )
    requests = [
        {
            "custom_id": cid,
            "params": {
                "model": model,
                "max_tokens": max_tokens,
                "system": system_blocks,
                "messages": [{"role": "user", "content": p}],
            },
        }
        for cid, p in items
    ]
    return client().messages.batches.create(requests=requests).id


def batch_results(batch_id):
    """Returns {custom_id: text} once the batch has ended, else None."""
    b = client().messages.batches.retrieve(batch_id)
    if b.processing_status != "ended":
        return None
    out = {}
    for r in client().messages.batches.results(batch_id):
        if r.result.type == "succeeded":
            out[r.custom_id] = r.result.message.content[0].text
    return out
