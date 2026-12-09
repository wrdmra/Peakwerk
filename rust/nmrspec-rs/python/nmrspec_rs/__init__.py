"""Rechenkerne des NMR-Spektrums für aprogram (ADR-011), gebaut aus rust/nmrspec-rs."""

from ._native import detrended_std, noise, quiet_window

__all__ = ["detrended_std", "noise", "quiet_window"]
