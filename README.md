# ENG-BMP9 peptide design workflow

本仓库用于复现 ENG-BMP9 生物活性热点多肽 binder 设计流程。

主要脚本：
- scripts/00_bootstrap_autodl.sh：安装环境和下载模型权重
- scripts/10_run_all_lengths.sh：运行 L30/L40/L50 候选生成
- scripts/20_collect_results.py：整理候选序列、PDB 和排序表

主要结果位于 outputs/complexa_eng_all_lengths_summary/。

注意：本仓库不上传 complexa.ckpt、complexa_ae.ckpt、AlphaFold2 参数等大模型文件。
