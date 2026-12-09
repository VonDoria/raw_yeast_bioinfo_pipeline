#!/usr/bin/env python3
"""
NOVOPlasty Configuration Generator Module
------------------------------------------
Reads a NOVOPlasty template configuration file and updates specified parameters
dynamically based on command-line key=value arguments or pipeline variables.
"""

import sys
import os
import re
from datetime import datetime

def update_novoplasty_config(template_path, output_path, params):
    """
    Updates specific parameter values inside a NOVOPlasty configuration file.

    Parameters:
        template_path (str): Path to the template config file.
        output_path (str): Path where the modified config file will be written.
        params (dict): Dictionary of key-value pairs to update in the config.
    """
    if not os.path.exists(template_path):
        print(f"[ERROR] Template configuration file not found: {template_path}", file=sys.stderr)
        sys.exit(1)

    with open(template_path, 'r', encoding='utf-8') as f:
        lines = f.readlines()

    updated_lines = []
    for line in lines:
        matched = False
        for key, value in params.items():
            # Match parameter keys (e.g., 'Project name', 'Seed Input') before the '=' sign
            pattern = rf"^({re.escape(key)}\s*=).*$"
            if re.match(pattern, line, re.IGNORECASE):
                # Standardize key alignment for high-quality formatting
                updated_lines.append(f"{key:<22}= {value}\n")
                matched = True
                break
        if not matched:
            updated_lines.append(line)

    # Ensure output directory exists
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)

    with open(output_path, 'w', encoding='utf-8') as f:
        f.writelines(updated_lines)

    print(f"[${datetime.now().strftime("%Y-%m-%d %H:%M:%S")}] [INFO] NOVOPlasty configuration successfully updated and saved to: {output_path}")

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(f"[{datetime.now().strftime("%Y-%m-%d %H:%M:%S")}] Usage: python generate_novoplasty_config.py <template_config> <output_config> [key=value ...]")
        sys.exit(1)

    template_cfg = sys.argv[1]
    output_cfg = sys.argv[2]

    # Parse command line key=value pairs
    param_dict = {}
    for arg in sys.argv[3:]:
        if "=" in arg:
            key, val = arg.split("=", 1)
            param_dict[key.strip()] = val.strip()

    update_novoplasty_config(template_cfg, output_cfg, param_dict)