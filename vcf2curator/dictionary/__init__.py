"""Readers for a Dictionary release and its partner gene tables."""

from vcf2curator.dictionary.release import (
    PartnerModels,
    Release,
    read_partner_models,
    read_release,
)

__all__ = ["PartnerModels", "Release", "read_partner_models", "read_release"]
