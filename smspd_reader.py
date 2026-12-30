"""
讀取 SMSPD 波形檔（.txt 和 .tdms），給 SMSPD_ana_for_eff_time_jitter_tdms_chatGPT_v3.py 使用。

用法：
    from smspd_reader import read_txt, read_tdms
    signal, trigger = read_txt('xxx_20mV.txt', max_rows=2500000)

兩個函式都回傳兩個一維陣列：signal（第 1 欄）和 trigger（第 2 欄），單位 V。

.txt 的範例格式（轉檔程式 rename_file_TDMS_convert_Chatgpt.py 的輸出）：

    1.9531250e-03 -7.3242188e-03
    -5.6152344e-03 -2.6855469e-03
    6.8359375e-02 -4.9804688e-01

    - 每列兩個數字，中間一個空格，沒有標題列
    - 每個數字都是 '%.7e'：負號（可有可無）、1 位整數、小數點、7 位小數、e、正負號、2 位指數

符合這個格式時用快速解析；只要有一處不同，整個檔案就改用 pandas 讀。
例如下面這些都會改用 pandas，結果一樣正確，只是比較慢：

      1.9531250e-03  -7.3242188e-03      ← 前面有空格、中間兩個空格（MATLAB save -ascii）
    0.001953125 -0.0073242188            ← 不是科學記號
    1.95312500e-03 -7.32421880e-03       ← 小數不是 7 位
"""

import os
import numpy as np
import pandas as pd

BLOCK_BYTES = 1024 * 1024      # 一次處理約 1 MB；一次處理整個檔案反而比較慢


def read_txt(path, max_rows):
    """讀文字檔的前 max_rows 列，回傳 (signal, trigger)。"""
    data = _read_txt_fast(path, max_rows)
    if data is None:
        print(f'  [提示] {os.path.basename(path)} 不是 %.7e 兩欄格式，改用 pandas 讀取')
        table = pd.read_csv(path, sep=r'\s+', header=None, nrows=max_rows,
                            dtype=np.float64, engine='c').values
        data = table[:, 0].copy(), table[:, 1].copy()
    return data


def read_tdms(path, group, signal_channel, trigger_channel):
    """讀 TDMS 檔，回傳 (signal, trigger)。"""
    from nptdms import TdmsFile
    # read() 一次讀完所有 channel；open() 會每個 channel 各掃一次檔案，檔案分很多段時較慢
    channels = TdmsFile.read(path)[group]
    data = np.stack([channels[signal_channel][:], channels[trigger_channel][:]])
    return data[0], data[1]


def _read_txt_fast(path, max_rows):
    """一塊一塊讀檔並解析；格式不符時回傳 None。"""
    signals, triggers = [], []                            # 每一塊的結果
    n_rows = 0
    with open(path, 'rb') as f:
        while n_rows < max_rows:
            text = f.read(BLOCK_BYTES) + f.readline()     # readline() 把最後一列補完整
            if not text:
                break                                     # 檔案讀完了
            block = _parse_block(text)
            if block is None:
                return None
            signal, trigger = block
            signals.append(signal)
            triggers.append(trigger)
            n_rows += signal.size
    if n_rows == 0:
        return None
    return np.concatenate(signals)[:max_rows], np.concatenate(triggers)[:max_rows]


def _parse_block(text):
    """把一段文字換成數字，回傳 (signal, trigger)；格式不符時回傳 None。

    每個數字的長度固定，所以找到 'e' 就知道其他字元的位置（以 e 的位置為 0）：

        字元    -    1    .    9531250    e    -    0    3
        位置   -10  -9   -8    -7 ~ -1    0    1    2    3
    """
    # 換行統一成 \n，並讓每列（包含第一列）前面都剛好有一個換行
    text = text.replace(b'\r\n', b'\n')
    if text.endswith(b'\n'):
        text = text[:-1]
    text = b'\n' + text
    chars = np.frombuffer(text, dtype=np.uint8)           # 每個字元的 ASCII 碼
    e = np.flatnonzero(chars == ord('e'))
    if e.size == 0 or e.size % 2 != 0 or e[0] < 10 or e[-1] + 4 != chars.size:
        return None

    # --- 1. 檢查小數點、正負號和分隔字元 ---
    negative     = chars[e - 10] == ord('-')
    exp_negative = chars[e + 1] == ord('-')
    exp_positive = chars[e + 1] == ord('+')
    if not (np.all(chars[e - 8] == ord('.')) and np.all(exp_negative | exp_positive)):
        return None

    # 數字前面的分隔字元：第 1 欄是換行，第 2 欄是空格，而且要緊接在前一個數字後面
    separator = e - 10 - negative
    if not (np.all(chars[separator[0::2]] == ord('\n'))
            and np.all(chars[separator[1::2]] == ord(' '))
            and np.all(separator[1:] == e[:-1] + 4)):
        return None

    # --- 2. 8 位數字合成一個整數，例如 1.9531250 → 19531250 ---
    integer = np.zeros(e.size, dtype=np.int64)
    for position in (-9, -7, -6, -5, -4, -3, -2, -1):
        digit = chars[e + position] - ord('0')            # uint8：不是 0-9 的字元會變成 > 9
        if digit.max() > 9:
            return None
        integer = integer * 10 + digit

    # --- 3. 兩位指數 ---
    tens = chars[e + 2] - ord('0')
    ones = chars[e + 3] - ord('0')
    if tens.max() > 9 or ones.max() > 9:
        return None
    exponent = tens.astype(np.int64) * 10 + ones
    exponent = np.where(exp_negative, -exponent, exponent) - 7     # -7：小數點往右移了 7 位
    if np.abs(exponent).max() > 22:                       # 10^22 以內 float64 才是精確值
        return None

    # --- 4. 整數 × 10^指數。負的指數用除的，才不會多一次捨入誤差 ---
    power = 10.0 ** np.arange(23)
    scale = power[np.abs(exponent)]
    value = np.where(exponent < 0, integer / scale, integer * scale)
    value = np.where(negative, -value, value)
    return value[0::2], value[1::2]                       # 每列兩個數字，輪流是第 1、2 欄
