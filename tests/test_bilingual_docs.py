"""Regression tests for bilingual (English / Simplified Chinese) documentation."""

from __future__ import annotations

import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

BILINGUAL_PAIRS: list[tuple[Path, Path]] = [
    (ROOT / "README.md", ROOT / "README.zh-CN.md"),
    (ROOT / "data" / "README.md", ROOT / "data" / "README.zh-CN.md"),
    (ROOT / "docs" / "RESULTS.md", ROOT / "docs" / "RESULTS.zh-CN.md"),
    (ROOT / "docs" / "STATISTICAL_ANALYSIS.md", ROOT / "docs" / "STATISTICAL_ANALYSIS.zh-CN.md"),
    (ROOT / "docs" / "BIOCHEM_QA_AUDIT.md", ROOT / "docs" / "BIOCHEM_QA_AUDIT.zh-CN.md"),
    (
        ROOT / "docs" / "LITERATURE_AND_BENCHMARK_GROUNDING.md",
        ROOT / "docs" / "LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md",
    ),
    (ROOT / "docs" / "GCP_V02_RERUN_PLAN.md", ROOT / "docs" / "GCP_V02_RERUN_PLAN.zh-CN.md"),
    (
        ROOT / "results" / "phase3" / "dataset_card_OpenFEC_Bench.md",
        ROOT / "results" / "phase3" / "dataset_card_OpenFEC_Bench.zh-CN.md",
    ),
    (
        ROOT / "results" / "openbigg_kinetics" / "dataset_card_README.md",
        ROOT / "results" / "openbigg_kinetics" / "dataset_card_README.zh-CN.md",
    ),
]

HF_DATASET_CARDS: list[Path] = [
    ROOT / "results" / "phase3" / "dataset_card_OpenFEC_Bench.md",
    ROOT / "results" / "phase3" / "dataset_card_OpenFEC_Bench.zh-CN.md",
    ROOT / "results" / "openbigg_kinetics" / "dataset_card_README.md",
    ROOT / "results" / "openbigg_kinetics" / "dataset_card_README.zh-CN.md",
]

CJK_RE = re.compile(r"[\u4e00-\u9fff]")
FENCE_RE = re.compile(r"```.*?```", re.DOTALL)
INLINE_CODE_RE = re.compile(r"`[^`\n]*`")
MD_LINK_RE = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")


class TestBilingualDocs(unittest.TestCase):
    def test_pairs_exist_utf8_and_cjk(self) -> None:
        for en_path, zh_path in BILINGUAL_PAIRS:
            self.assertTrue(en_path.is_file(), f"Missing EN doc: {en_path}")
            self.assertTrue(zh_path.is_file(), f"Missing ZH doc: {zh_path}")
            en_text = en_path.read_text(encoding="utf-8")
            zh_text = zh_path.read_text(encoding="utf-8")
            self.assertGreater(len(en_text.strip()), 0)
            self.assertRegex(zh_text, CJK_RE, f"No CJK characters found in {zh_path}")

    def test_bidirectional_language_switchers(self) -> None:
        for en_path, zh_path in BILINGUAL_PAIRS:
            en_text = en_path.read_text(encoding="utf-8")
            zh_text = zh_path.read_text(encoding="utf-8")
            self.assertIn(
                f"({zh_path.name})",
                en_text,
                f"EN doc {en_path} missing switcher link to {zh_path.name}",
            )
            self.assertIn(
                f"({en_path.name})",
                zh_text,
                f"ZH doc {zh_path} missing switcher link to {en_path.name}",
            )

    def test_relative_links_resolve(self) -> None:
        for en_path, zh_path in BILINGUAL_PAIRS:
            for doc in (en_path, zh_path):
                text = FENCE_RE.sub("", doc.read_text(encoding="utf-8-sig"))
                text = INLINE_CODE_RE.sub("", text)
                for match in MD_LINK_RE.finditer(text):
                    raw = match.group(1).strip().strip("<>")
                    if (
                        not raw
                        or raw.startswith(("http://", "https://", "mailto:", "#"))
                    ):
                        continue
                    target_rel = raw.split("#", 1)[0]
                    if not target_rel:
                        continue
                    resolved = (doc.parent / target_rel).resolve()
                    if not resolved.exists() and doc.parent == ROOT / "results" / "phase3" and target_rel == "LICENSE":
                        resolved = (ROOT / "LICENSE").resolve()
                    self.assertTrue(
                        resolved.exists(),
                        f"Broken relative link {raw!r} in {doc.relative_to(ROOT)}",
                    )

    def test_hf_dataset_cards_keep_yaml_frontmatter_on_line_1(self) -> None:
        for card in HF_DATASET_CARDS:
            raw = card.read_bytes()
            self.assertFalse(
                raw.startswith(b"\xef\xbb\xbf"),
                f"Dataset card {card.relative_to(ROOT)} must not start with a UTF-8 BOM",
            )
            text = raw.decode("utf-8")
            self.assertTrue(
                text.startswith("---\n") or text.startswith("---\r\n"),
                f"Dataset card {card.relative_to(ROOT)} must start with YAML frontmatter '---'",
            )

    def test_v02_numeric_invariants_synced_across_languages(self) -> None:
        for token in ("53,627", "53,977", "91.96%", "486/486", "126/126", "v0.2.0"):
            for path in (
                ROOT / "README.md",
                ROOT / "README.zh-CN.md",
                ROOT / "docs" / "RESULTS.md",
                ROOT / "docs" / "RESULTS.zh-CN.md",
            ):
                self.assertIn(token, path.read_text(encoding="utf-8"), f"Missing {token!r} in {path}")
        zh_stats = (ROOT / "docs" / "STATISTICAL_ANALYSIS.zh-CN.md").read_text(encoding="utf-8")
        for token in ("53,627", "53,977", "91.96%", "100.00%"):
            self.assertIn(token, zh_stats, f"Missing {token!r} in STATISTICAL_ANALYSIS.zh-CN.md")


if __name__ == "__main__":
    unittest.main()
