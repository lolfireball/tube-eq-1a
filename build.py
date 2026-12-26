#!/usr/bin/env python3
"""Builds TUBE EQ 1A with the SDK's tools/build.py. Takes the same options, without the project folder.

The circuit model needs two compiler settings the SDK does not use, so run this instead of tools/build.py:
  C++20, and fused multiply-add (one instruction, one rounding). ClouDSP turns that off to get the
  same bits on every computer; here it saves CPU and by itself moves the output by less than -130 dB.
"""
import os
import sys

PROJECT = os.path.dirname(os.path.abspath(__file__))
SDK = os.path.abspath(os.environ.get("MPC_SDK") or os.path.join(PROJECT, "..", ".."))
if not os.path.isfile(os.path.join(SDK, "tools", "build.py")):
    sys.exit("MPC Plugin Builder SDK not found in %s.\n"
             "Set MPC_SDK to its folder, or put this project in the SDK's plugins/ folder. See README.md, Build." % SDK)
with open(os.path.join(SDK, "framework", "mpc_plugin.h"), encoding="utf-8") as framework:
    if "notifyHostAllParametersChanged" not in framework.read():
        print("NOTE: this SDK does not have sdk-patch/knobs-follow-presets.patch: on the MPC the knobs will not move\n"
              "      when a preset is loaded (the sound is right). See README.md, Build.\n")
sys.path.insert(0, os.path.join(SDK, "tools"))
sys.path = [p for p in sys.path if os.path.abspath(p or ".") != PROJECT]   # "import build" must find the SDK's
import build  # noqa: E402

build.COMMON_FLAGS[:] = ["-std=c++20" if f.startswith("-std=") else f for f in build.COMMON_FLAGS] + ["-ffp-contract=fast"]
sys.exit(build.main([PROJECT] + sys.argv[1:]))
