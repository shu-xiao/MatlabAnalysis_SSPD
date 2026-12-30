"""
TDMS -> txt 自動轉換器（對應 rename_file_TDMS_convert_Chatgpt.m）

加速版：用多核心同時處理多個 TDMS 檔案。

輸出：<TDMS 資料夾>/Pulse_<波長>_<功率>nW_<角度>degrees/
      <樣品>_Pulse_<波長>nm_rep<重複率>MHz_<功率>nW_<角度>degrees_<電流>uA_<電壓>mV.txt
波長、重複率、功率、角度取自資料夾路徑，路徑沒有才看 TDMS 檔名；樣品、電流、電壓取自 TDMS 檔名。

執行方式：
    1) 不帶參數 — 使用「設定區」的 folder_path
       python rename_file_TDMS_convert_Chatgpt.py

    2) 指定資料夾
       python rename_file_TDMS_convert_Chatgpt.py -d "C:\\path\\to\\folder"

    3) 指定單一檔案
       python rename_file_TDMS_convert_Chatgpt.py -i "C:\\path\\to\\file.tdms"
"""

import os
import re
import sys
import argparse
import numpy as np
from multiprocessing import Pool, cpu_count
from nptdms import TdmsFile


def normalize_path(path_str: str) -> str:
    """
    跨平台路徑正規化，讓 Windows 路徑和 WSL 路徑互通。

    在 WSL/Linux 下執行時：
      E:\\SNSPD\\foo  或  E:/SNSPD/foo  ->  /mnt/e/SNSPD/foo
    在 Windows 下執行時：
      /mnt/e/SNSPD/foo  ->  E:\\SNSPD\\foo
    其他情況（相對路徑、已是正確格式）保持不變。
    """
    if not path_str:
        return path_str

    if sys.platform == 'win32':
        # Windows host：把 WSL 路徑轉成 Windows 路徑
        m = re.match(r'^/mnt/([a-zA-Z])(/.*)$', path_str)
        if m:
            drive = m.group(1).upper()
            rest = m.group(2).replace('/', '\\')
            return f"{drive}:{rest}"
        return path_str

    # WSL / Linux host：把 Windows 路徑（含反斜線或正斜線）轉成 /mnt/X/...
    m = re.match(r'^([A-Za-z]):[\\/](.*)$', path_str)
    if m:
        drive = m.group(1).lower()
        rest = m.group(2).replace('\\', '/')
        return f"/mnt/{drive}/{rest}"
    return path_str


# =====================================================================
# 進度條工具
# =====================================================================
def _run_with_progress(pool, fn, args_list, desc='Processing'):
    """把 pool.imap_unordered 包上 tqdm 進度條；沒裝 tqdm 時自動退回純文字計數"""
    try:
        from tqdm import tqdm
        return list(tqdm(pool.imap_unordered(fn, args_list),
                         total=len(args_list), desc=desc, unit='file'))
    except ImportError:
        results = []
        n = len(args_list)
        for i, r in enumerate(pool.imap_unordered(fn, args_list), 1):
            print(f'\r  {desc}: {i}/{n}', end='', flush=True)
            results.append(r)
        print()
        return results


# =====================================================================
# 設定區 — 請依實驗環境修改
# =====================================================================

# TDMS 檔所在的資料夾
folder_path = r'E:\SMSPD_NbTiN_1\Laser\1-1\20250108\12\Pulse\450\10000kHz\800nW\0degrees\20250108_011217'

# 輸出資料夾（一般和 folder_path 相同）
Save_Adress = folder_path

# 備用的實驗參數字串：平常留空，程式會自動從資料夾路徑和 TDMS 檔名取得。
# 只有兩邊都找不到的項目才會用這裡的值（使用時會印出提示）。
# 範例：Exp_para = 'SMSPD_NbTiN_1_1-1_Pulse_450_800nW_0degrees_'
Exp_para = ''

# 平行處理用幾個核心。-1 表示用滿全部 CPU 核心；想保守一點可以設成 4
NUM_WORKERS = -1


# =====================================================================
# 工作函式：每個核心會分別呼叫這個函式來處理一個 TDMS 檔
# =====================================================================
def _labels_from_name(name):
    """從檔名（或 Exp_para）抓樣品名和實驗參數；找不到的項目不放進 dict。"""
    patterns = {
        'sample':     r'^(.+?)_Pulse_',
        'wavelength': r'(?:^|_)Pulse_(\d{3,4})(?:nm)?(?=_)',
        'rep_mhz':    r'_rep(\d+(?:\.\d+)?)MHz',
        'power_nw':   r'_(\d+)nW',
        'angle':      r'_(\d+)degrees',
    }
    found = {key: re.search(pattern, name) for key, pattern in patterns.items()}
    return {key: m.group(1) for key, m in found.items() if m}


def _labels_from_path(folder):
    """從資料夾路徑抓實驗參數，例如 .../Pulse/515/10000kHz/2000nW/0degrees/..."""
    parts = re.split(r'[\\/]+', folder)
    labels = {}
    for i, part in enumerate(parts):   # 同一項目出現多次時，以最內層的資料夾為準
        if i > 0 and parts[i - 1].lower() == 'pulse':
            m = re.fullmatch(r'(\d{3,4})(?:nm)?', part)
            if m:
                labels['wavelength'] = m.group(1)
        for key, pattern in (('rep_khz', r'(\d+(?:\.\d+)?)kHz'),
                             ('power_nw', r'(\d+)nW'), ('angle', r'(\d+)degrees')):
            m = re.fullmatch(pattern, part)
            if m:
                labels[key] = m.group(1)
    if 'rep_khz' in labels:
        labels['rep_mhz'] = f"{float(labels.pop('rep_khz')) / 1000:g}"
    return labels


def build_output_name(filename, folder, fallback=''):
    """決定一個 TDMS 檔的輸出位置。回傳 (子資料夾, txt 檔名, 要提醒的訊息)；資訊不足時報錯。"""
    m_mV = re.search(r'_(\d+)mV', filename)
    if not m_mV:
        raise ValueError('檔名找不到電壓（例如 _100mV）')
    m_uA = re.search(r'_(\d+)uA', filename)

    from_path, from_name = _labels_from_path(folder), _labels_from_name(filename)
    labels = {**from_name, **from_path}
    notes = [f'{key}：路徑是 {from_path[key]}、檔名是 {from_name[key]}，以路徑為準'
             for key in from_path if from_name.get(key, from_path[key]) != from_path[key]]
    for key, value in _labels_from_name(fallback).items():
        if key not in labels:
            labels[key] = value
            notes.append(f'{key}：路徑和檔名都沒有，使用 Exp_para 的 {value}')

    required = {'sample': '樣品名', 'wavelength': '波長', 'power_nw': '功率 (nW)', 'angle': '角度 (degrees)'}
    missing = [text for key, text in required.items() if key not in labels]
    if missing:
        raise ValueError(f"路徑和檔名都找不到{'、'.join(missing)}，請填設定區的 Exp_para")
    if not m_uA:
        notes.append('檔名找不到電流（例如 _900uA），輸出檔名不含電流，v2 分析程式會無法讀取')

    power_angle = f"{labels['power_nw']}nW_{labels['angle']}degrees"
    rep = f"_rep{labels['rep_mhz']}MHz" if 'rep_mhz' in labels else ''
    current = f'_{int(m_uA.group(1))}uA' if m_uA else ''
    return (f"Pulse_{labels['wavelength']}_{power_angle}",
            f"{labels['sample']}_Pulse_{labels['wavelength']}nm{rep}_{power_angle}"
            f"{current}_{int(m_mV.group(1))}mV.txt",
            notes)


def _format_repeated(values, end):
    """ADC 數據只有少數幾種值：每種只格式化一次再查表。種類太多時回傳 None。"""
    # 用位元比較，-0.0 和 0.0 才不會被當成同一個值
    bits = np.ascontiguousarray(values, dtype=np.float64).view(np.int64)
    if np.unique(bits[:100000]).size > 20000:
        return None                       # 幾乎不重複，不用再排序整個檔案
    unique, index = np.unique(bits, return_inverse=True)
    if unique.size > 65536:
        return None
    text = np.array([f'{v:.7e}{end}' for v in unique.view(np.float64).tolist()], dtype='S')
    return text[index]


def write_two_columns(path, signal, trigger, chunk=50000):
    """寫成兩欄 '%.7e' 文字檔，內容和 pandas to_csv 相同，但快很多。"""
    if len(signal) != len(trigger):
        raise ValueError(f'signal（{len(signal)} 點）和 trigger（{len(trigger)} 點）長度不同')
    first  = _format_repeated(signal, ' ')
    second = _format_repeated(trigger, os.linesep) if first is not None else None
    if second is not None:
        with open(path, 'wb') as f:
            for i in range(0, len(signal), chunk):
                a, b = first[i:i + chunk], second[i:i + chunk]
                row = np.empty(len(a), dtype=[('a', a.dtype), ('b', b.dtype)])
                row['a'], row['b'] = a, b
                raw = np.frombuffer(row.tobytes(), dtype=np.uint8)
                f.write(raw[raw != 0].tobytes())     # 去掉固定寬度字串補的空位元組
        return
    with open(path, 'w', encoding='ascii') as f:
        for i in range(0, len(signal), chunk):
            block = np.column_stack([signal[i:i + chunk], trigger[i:i + chunk]])
            f.write('%.7e %.7e\n' * len(block) % tuple(block.ravel().tolist()))


def convert_one_file(args):
    """轉一個檔。回傳錯誤訊息，成功時回傳 None。"""
    filename, folder_path, out_path = args
    try:
        tdms = TdmsFile.read(os.path.join(folder_path, filename))
        group = tdms['ADC Readout Channels']
        write_two_columns(out_path, group['chSig'][:], group['chTrig'][:])
    except Exception as exc:
        return f'{filename}: {type(exc).__name__}: {exc}'
    return None


# =====================================================================
# 主程式
# Windows 上使用 multiprocessing 必須包在 if __name__ == '__main__': 裡面，
# 否則 worker 啟動時會無限重複跑這段程式
# =====================================================================
if __name__ == '__main__':
    # --- CLI 覆寫 ---
    parser = argparse.ArgumentParser(description='TDMS -> txt converter')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('-i', '--input', metavar='FILE', help='單一 .tdms 檔')
    group.add_argument('-d', '--dir',   metavar='DIR',  help='含 .tdms 檔的資料夾')
    cli = parser.parse_args()

    if cli.input:
        cli_input = normalize_path(cli.input)
        folder_path = os.path.dirname(os.path.abspath(cli_input))
        Save_Adress = folder_path
        file_list = [os.path.basename(cli_input)]
    elif cli.dir:
        folder_path = normalize_path(cli.dir)
        Save_Adress = folder_path
        file_list = [f for f in os.listdir(folder_path) if f.lower().endswith('.tdms')]
        file_list.sort()
    else:
        folder_path = normalize_path(folder_path)
        Save_Adress = folder_path
        file_list = [f for f in os.listdir(folder_path) if f.lower().endswith('.tdms')]
        file_list.sort()

    print(f'找到 {len(file_list)} 個 .tdms 檔')

    # 先決定每個檔案的輸出位置；標籤不足或會互相覆蓋的檔案不轉，最後一起列出
    label_folder = os.path.abspath(folder_path)
    outputs, errors, all_notes = {}, [], {}
    for f in file_list:
        try:
            sub_dir, out_name, notes = build_output_name(f, label_folder, Exp_para)
        except ValueError as exc:
            errors.append(f'{f}: {exc}')
            continue
        outputs.setdefault(os.path.join(Save_Adress, sub_dir, out_name), []).append(f)
        for note in notes:
            all_notes.setdefault(note, []).append(f)
    for note, files in all_notes.items():
        print(f'  [提示] {note}（{len(files)} 個檔案）')

    args_list = []
    for out_path, sources in outputs.items():
        if len(sources) > 1:
            errors.append(f"{'、'.join(sources)}: 都會輸出成 {os.path.basename(out_path)}，為避免覆蓋都沒有轉")
        else:
            args_list.append((sources[0], folder_path, out_path))

    # 建立輸出資料夾（worker 開始之前一定要先建好）
    for output_dir in sorted({os.path.dirname(a[2]) for a in args_list}):
        os.makedirs(output_dir, exist_ok=True)
        print(f'資料將輸出到: {output_dir}')

    if args_list:
        # 決定 worker 數量（不超過檔案數）
        n_workers = min(cpu_count() if NUM_WORKERS == -1 else NUM_WORKERS, len(args_list))
        print(f'使用 {n_workers} 個核心平行處理')
        with Pool(processes=n_workers) as pool:
            results = _run_with_progress(pool, convert_one_file, args_list, desc='Converting TDMS')
        errors += [r for r in results if r]

    if errors:
        print(f'[警告] {len(errors)} 項沒有轉檔：')
        for e in errors:
            print(f'  - {e}')
        sys.exit(1)
    print('Done')
