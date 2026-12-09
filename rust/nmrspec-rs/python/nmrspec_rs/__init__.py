"""Rechenkerne des NMR-Spektrums für aprogram (ADR-011), gebaut aus rust/nmrspec-rs."""

from ._native import detrended_std, find_peaks, fwhm, noise, quiet_window, runs

__all__ = ["detrended_std", "find_peaks", "fwhm", "noise", "quiet_window", "runs"]
