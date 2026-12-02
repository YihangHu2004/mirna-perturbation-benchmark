#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
import hashlib,sys
from pathlib import Path
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'external/miRVerified_2026_v3.csv'
if not p.exists(): raise SystemExit('FAIL_CLOSED: official miRVerified v3 source is absent')
h=hashlib.sha256(p.read_bytes()).hexdigest(); expected='2fdd728af15b3ac0705b482a0dcc15db80a9df1c19da37a8ff659ca8a8b62e46'
if h!=expected: raise SystemExit(f'FAIL_CLOSED: source hash mismatch {h}')
print('SOURCE_HASH_PASS')
