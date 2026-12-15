#!/usr/bin/env python3
"""Inject data.json into template.html -> index.html"""
import os
H = os.path.dirname(os.path.abspath(__file__))
t = open(os.path.join(H, "template.html"), encoding="utf-8").read()
d = open(os.path.join(H, "data.json"), encoding="utf-8").read().replace("</", "<\\/")
open(os.path.join(H, "index.html"), "w", encoding="utf-8").write(t.replace("/*DATA*/", d))
print("ok", len(t) + len(d))
