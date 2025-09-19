# ตัวเปรียบเทียบผลวิเคราะห์ Neisseria gonorrhoeae
**NF (Neissflow) vs TP/PW (TheiaProk + Pathogenwatch)**

สคริปต์นี้ใช้รวมและเปรียบเทียบผลจาก 2 เวิร์กโฟลว์ของ NG:
- **NF**: รายงานสรุปรวมจาก Neissflow (`complete_final_report.tsv`)
- **TP/PW**: ตาราง TheiaProk ที่ export จาก Terra (คอลัมน์แรกเป็น `entity:*_id`) และไฟล์ **AMRsearch/Pathogenwatch JSON ZIP** ซึ่งสร้างจากคอลัมน์ **`amr_search_results`** (ดูด้านล่าง)

ผลลัพธ์จะเป็น TSV และ XLSX ที่มี **AMR**, **NG-MAST/NG-STAR**, และ **QC** เท่าที่เกี่ยวข้อง (Depth, Percent coverage, BUSCO, N50) พร้อมตัดคอลัมน์ที่ไม่เกี่ยวข้อง (`gs://…`, docker/image/registry และรายการที่ถูกกำหนดให้ซ่อนถาวร)

---

## 1) สภาพแวดล้อม (venv + pip)

```bash
python3 -m venv venv-ng
source venv-ng/bin/activate
python -m pip install --upgrade pip
pip install pandas xlsxwriter tomli
```

---

## 2) ไฟล์ที่ต้องมี (วางในโฟลเดอร์เดียวกับสคริปต์)

- `ng_workflow_compare.py`  *(ตัวสคริปต์)*
- **NF**: `complete_final_report.tsv` *(รายงานสรุปของ Neissflow)*
- **TP export**: ไฟล์ TSV ของ TheiaProk ที่ export ทั้งตารางจาก Terra (คอลัมน์แรก `entity:*_id`)
  - สามารถใช้ไฟล์เดียวกันนี้เป็น **FASTQ manifest** ได้
- **PW JSON ZIP (แนะนำ)**: สร้างจากคอลัมน์ `amr_search_results` ของ TP (ดู §3)
- **ไฟล์กฎ (ฐานข้อมูล)**:
  - `485.toml` *(จำเป็น; ชุดกฎ/กลไกมาตรฐาน)*
  - `pw_rules.toml` *(ตัวเลือก; alias/shim เพื่อช่วยจับคู่ชื่อองค์ประกอบ)*

---

## 3) การสร้างไฟล์ PW JSON ZIP จาก TheiaProk (Terra)

ในตาราง TP จะมีคอลัมน์ **`amr_search_results`** (ไฟล์ JSON ของ PW ต่อหนึ่งตัวอย่าง)
ให้ zip คอลัมน์นี้ด้วยเวิร์กโฟลว์ **Zip_Column_Content_PHB**:
- Workflow: `Zip_Column_Content_PHB`
- Repo: https://github.com/theiagen/public_health_bioinformatics/blob/v3.1.1/workflows/utilities/file_handling/wf_zip_column.wdl
- ระบุชื่อคอลัมน์: **`amr_search_results`**
- ไฟล์ ZIP ที่ได้ (เช่น `AMR_search_JSON.zip`) ใช้เป็นค่า `--pathogenwatch-zip`

> เมื่อมี ZIP ดังกล่าว สคริปต์จะใช้ค่า **`resistanceProfile`** ต่อแต่ละยาโดยตรงจาก PW
> หากไม่มี ZIP ก็ยังประเมินหลักฐานจาก NF ด้วย `485.toml` ได้เช่นเดิม

---

## 4) คำสั่งรัน

### มี PW JSON (แนะนำ)
```bash
python3 ng_workflow_compare.py   --neissflow-tsv complete_final_report.tsv   --theiaprok-tsv NG_Bangrak_250909.tsv   --fastq-tsv   NG_Bangrak_250909.tsv   --pathogenwatch-zip AMR_search_JSON.zip   --pw-rules-toml pw_rules.toml   --config-toml  485.toml   --out-xlsx NG_compare.xlsx   --out-tsv  NG_compare.tsv   --verbose
```

### ไม่มี PW JSON
```bash
python3 ng_workflow_compare.py   --neissflow-tsv complete_final_report.tsv   --theiaprok-tsv NG_Bangrak_250909.tsv   --fastq-tsv   NG_Bangrak_250909.tsv   --config-toml 485.toml   --out-xlsx NG_compare.xlsx   --out-tsv  NG_compare.tsv   --verbose
```

---

## 5) สรุปการทำงานของสคริปต์

- **Sample ID (รู้จักรูปแบบ Terra)**: จับ `entity:*_id` แปลงเป็น `Sample_ID` และสร้าง `sample_key` เพื่อ join ข้ามไฟล์ได้แน่นอน
- **คัดคอลัมน์ของ TP**: เก็บเฉพาะ NG-MAST/NG-STAR/MLST และ **QC** ที่ต้องใช้ (Depth, Percent coverage, **BUSCO**, **N50**); ตัดคอลัมน์ว่าง, `gs://…`, docker/image/registry และรายชื่อที่สั่งซ่อนถาวร
- **อ่าน PW (ถ้ามี)**: ใช้ **`resistanceProfile`** ต่อแต่ละยา →
  - `PW_AMR_*` (ให้ค่า R เมื่อ PW ระบุ RESISTANT), `PW_State_*`, `PW_Evidence_*` (determinants), `PW_Rules_*` (rule ที่ใช้)
- **หลักฐานจาก NF**: ดึงองค์ประกอบจาก NF (gyrA, parC, rpsJ, 23S; penA, ponA1; porB; โปรโมเตอร์ mtrR) แล้วเทียบกับ **`485.toml`** → `NF_AMR_*`, `NF_State_*`, `NF_Evidence_*`
- **เทียบผล AMR ต่อยา**: (AZM, CRO, CFM, CIP, PEN, SMX, SPT, TCY) → `Concordance_*` + `Evidence_*` แบบย่อ
  - **สำหรับ CRO/CFM**: ถ้า PW ไม่เรียก **RESISTANT** แต่พบ marker ที่เกี่ยวข้องกับ ESC (เช่น penA mosaic/A501*, porB G120/A121, โปรโมเตอร์ mtrR) จะรายงาน **“POTENTIAL DECREASED S (SEE EVIDENCE)”** (จะไม่บังคับให้เป็น R)
- **ลำดับคอลัมน์ผลลัพธ์**: `Sample_ID` → NG-MAST/NG-STAR → บล็อกต่อยา (PW_State, NF_State, Concordance, PW_Rules, Evidence) → typing อื่น ๆ → QC
- **ไฟล์ผลลัพธ์**: `NG_compare.tsv` และ `NG_compare.xlsx` (มีตัวกรองหัวตาราง, คงหัวตาราง; ช่อง `Concordance = N/A` ถูกไฮไลต์สีเทา)

---

## 6) แก้ไขปัญหาเบื้องต้น

- ไม่มี `sample_id`: ปกติ สคริปต์จะจับ `entity:*_id` ให้อัตโนมัติ ใช้ `--verbose` เพื่อตรวจว่าหยิบคอลัมน์ใด
- คอลัมน์ PW ว่าง: ตรวจ path ของ `--pathogenwatch-zip` ว่าชี้ ZIP จาก `amr_search_results` แล้วหรือยัง
- **CRO/CFM**: สคริปต์จะให้ **R** ต่อเมื่อ PW ระบุจริง ๆ เท่านั้น หากพบ marker แต่ PW ไม่เรียก R จะแสดง **“POTENTIAL DECREASED S …”**
- คอลัมน์จุกจิกเยอะ: มี deny-list และกติกาตัดคอลัมน์อัตโนมัติอยู่แล้ว หากต้องการซ่อนเพิ่ม แจ้งรายการได้

---

## 7) ขอบคุณ

- การตีความกฎอิงจากไฟล์มาตรฐาน **`485.toml`** และ alias ใน **`pw_rules.toml`**
- ยูทิลิตี้ `Zip_Column_Content_PHB` เป็นของโปรเจกต์ theiagen/public_health_bioinformatics
