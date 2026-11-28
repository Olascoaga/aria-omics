"""Verify every prespecified Preprint v1 manuscript constant matches its committed receipt."""
from __future__ import annotations

from scripts import verify_preprint_v1_claims as vpc


def test_all_preprint_v1_claims_match_committed_receipts():
    records, failures = vpc.verify_claims()
    assert len(records) >= 70
    assert not failures, "Manuscript claim-to-receipt mismatches:\n" + "\n".join(failures)
    assert all(r["verified"] for r in records)
