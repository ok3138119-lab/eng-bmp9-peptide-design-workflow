#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
环境检查脚本：在运行流程之前执行此脚本，
确认所有必要依赖和工具都已正确安装。
"""

import subprocess
import sys


def check(label, fn):
    """运行一个检查函数，打印结果。"""
    try:
        result = fn()
        print(f"  [OK]  {label}: {result}")
        return True
    except Exception as e:
        print(f"  [FAIL] {label}: {e}")
        return False


def check_python_package(pkg, import_name=None):
    """检查Python包是否可以导入。"""
    name = import_name or pkg
    import importlib
    mod = importlib.import_module(name)
    version = getattr(mod, "__version__", "version unknown")
    return version


def check_cli_tool(cmd):
    """检查命令行工具是否可用。"""
    result = subprocess.run(
        cmd, capture_output=True, text=True
    )
    # 取第一行输出作为版本信息
    first_line = (result.stdout or result.stderr).strip().split("\n")[0]
    return first_line[:80]


def main():
    print("=" * 55)
    print("  Peptide Design Pipeline — 环境检查")
    print("=" * 55)

    failures = 0

    print("\n[1] Python 核心依赖")
    checks = [
        ("MDAnalysis", lambda: check_python_package("MDAnalysis")),
        ("numpy",      lambda: check_python_package("numpy")),
        ("pdbfixer",   lambda: check_python_package("pdbfixer")),
        ("openmm",     lambda: check_python_package("openmm")),
        ("yaml",       lambda: check_python_package("pyyaml", "yaml")),
    ]
    for label, fn in checks:
        if not check(label, fn):
            failures += 1

    print("\n[2] 可选依赖（缺失不影响主流程）")
    optional = [
        ("matplotlib", lambda: check_python_package("matplotlib")),
    ]
    for label, fn in optional:
        check(label, fn)   # 可选项失败不计入 failures

    print("\n[3] 命令行工具")
    cli_checks = [
        ("gmx (GROMACS)",
         lambda: check_cli_tool(["gmx", "--version"])),
    ]
    for label, fn in cli_checks:
        if not check(label, fn):
            failures += 1

    print("\n" + "=" * 55)
    if failures == 0:
        print("  全部必要依赖检查通过，可以开始运行流程。")
    else:
        print(f"  有 {failures} 项检查未通过，请按照 README 安装依赖后重试。")
        sys.exit(1)
    print("=" * 55)


if __name__ == "__main__":
    main()
