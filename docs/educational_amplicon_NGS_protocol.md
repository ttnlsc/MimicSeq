# Синтетические NGS-данные для учебных клинических кейсов

Версия 2 • 06.12.2026 • Linux / Bash • Development snapshot

Цель: получить полностью синтетические ампликоновые paired-end FASTQ для обучения и тестирования NGS-пайплайнов. BAM и VCF получают внешними инструментами. Не использовать данные реальных пациентов. Это учебная модель, а не валидированный симулятор клинической лаборатории.

**Статус:** генерация референсных FASTQ, профиль качества, ошибки секвенирования, упрощённые FFPE-замены и неравномерность покрытия реализованы и функционально проверены. Функции `apply_variant()` и `parse_amplicon_header()` реализованы и покрыты модульными тестами, но пока не подключены к основному циклу. Импорт VCF и внесение вариантов на уровне молекул — в разработке. BAMSurgeon остаётся экспериментальным альтернативным способом внесения вариантов; его ограничения описаны ниже.

## 0. Структура проекта и окружение

```text
MimicSeq/
  scripts/simulate_amplicons.py
  environment.yml
  tests/
  input/amplicons.bed         # реальные границы ампликонов, не merge
  input/targets.bed           # регионы для calling, желательно без праймеров
  truth/requested.vcf         # запланированные варианты и VAF
  truth/snvs.tsv              # для старой версии BAMSurgeon
  truth/indels.tsv            # для старой версии BAMSurgeon
  work/                       # промежуточные FASTQ/BAM и логи
  results/                    # итоговый BAM/VCF
```

```bash
# Запускать из каталога проекта в Bash.
set -euo pipefail
REF=$(realpath ../ref/hg38.p14.fa)  # изменить, если референс в другом месте
AMP=input/amplicons.bed
TARGETS=input/targets.bed
T=8
mkdir -p input truth work results
```

Основной генератор использует стандартную библиотеку Python 3.10+ (`zip(..., strict=True)`); проверенное окружение — Python 3.11.9. Для извлечения ампликонов, выравнивания, контроля и calling используются внешние инструменты. GATK опционален. Создать окружение из корня репозитория:

```bash
mamba env create -f environment.yml
mamba activate mimicseq
```

Если окружение уже создано, достаточно его активировать. Для BAMSurgeon проверена версия 1.4.1 с `addsnv.py` и `addindel.py`, BWA-MEM и Picard. Перед использованием проверять help локальной версии.

```bash
samtools --version | head -n 2
bcftools --version | head -n 2
bedtools --version
python --version
# Если индексы уже существуют, повторять не нужно:
# samtools faidx "$REF"
# bwa index "$REF"
# gatk CreateSequenceDictionary -R "$REF"   # для GATK, если нет .dict
```

Важно: одинаковые сборка и имена хромосом в BED, FASTA, VCF и BAM. BED — 0-based half-open, VCF POS — 1-based. Все аллели задавать на прямой геномной цепи, а не в направлении транскрипта.

## 1. Получение последовательностей ампликонов

```bash
# Проверка длин и количества интервалов (BED3+, без заголовков).
awk 'BEGIN{OFS="\t"} NF>=3 {print $1,$2,$3,$3-$2}' "$AMP" | head
# Не применять bedtools merge: иначе теряются границы отдельных ампликонов.
bedtools getfasta -fi "$REF" -bed "$AMP" -fo work/amplicons.fa
```

По умолчанию getfasta извлекает последовательность прямой цепи. Не нужен `-s`: направление пар задается при симуляции. BED с координатами полной молекулы (с праймерами) имитирует непроклиппированные риды; BED без праймеров — условно уже обрезанную библиотеку. Это разные модели, не смешивать. Если имеются только интервалы экзонов, они не заменяют границы ампликонов.

## 2. Ампликоновая симуляция

```bash
python scripts/simulate_amplicons.py \
    --fasta work/amplicons.fa \
    --out work/reference \
    --read-length 150 \
    --pairs 200 \
    --error-rate 0.001 \
    --ffpe-error-rate 0 \
    --sigma 0 \
    --seed 42
```

- R1 и R2 берутся с противоположных концов молекулы, одна из двух ориентаций выбирается случайно. При необходимости под конкретный набор можно зафиксировать ориентацию в скрипте.
- `--pairs`: среднее число пар на ампликон (точное при sigma=0); 200 — стартовый пример, не обязательная глубина. `--sigma 0` — равномерное число пар, `--sigma 0.35` — вариабельность (логнормальная модель).
- `--error-rate 0.001`: целевая средняя вероятность замены при секвенировании. Вероятности распределяются по позициям согласно профилю качества и масштабируются отдельно для каждого рида. При `0` ошибки прочтения отключены, всем основаниям присваивается Q40. При очень высоких частотах ограничение вероятности единицей может изменить фактическое среднее.
- `--q-start 39`, `--q-end-r1 34`, `--q-end-r2 32`, `--quality-power 6`, `--quality-sd 0.5`: параметры исходного позиционного профиля; итоговые Phred пересчитываются после масштабирования, поэтому начальные и конечные значения не являются гарантированными значениями выходного FASTQ.
- `--ffpe-error-rate 0.01`: вероятность закрепившейся замены C>T или G>A на подходящее основание C/G в индивидуальной молекуле. В перекрытии R1/R2 изменения согласованы до добавления ошибок секвенирования. При `0` FFPE-замены отключены. Модель не воспроизводит PCR-клональность, ориентационный bias или полный спектр FFPE-повреждений.
- Нет модели PCR stutter, UMI, GC bias, адаптеров и off-target ридов. Ошибки секвенирования пока ограничены заменами.
- Длина рида ограничена длиной ампликона. Если ампликон короче 150 nt, имитируются уже очищенные от адаптеров короткие риды. Если длина ампликона >300 nt, в середине остаётся непокрытая область (если нет другого ампликона).
- 200 пар дают ~200× на неперекрывающихся участках и ~400× сырых ридов в перекрытии mates; это не 400 независимых молекул. Перекрытия соседних ампликонов дополнительно увеличивают глубину.
- Файл `work/reference.amplicons.tsv` содержит идентификатор, референсную длину, номинальную длину рида и количество пар для каждого ампликона. Уникальные имена ридов не содержат пациентских данных. Seed обеспечивает воспроизводимость содержимого FASTQ при неизменных параметрах и версии Python.

```bash
zcat work/reference_R1.fastq.gz | head -n 40 || true
zcat work/reference_R2.fastq.gz | head -n 40 || true
# Подсчёт числа пар: числа R1 и R2 должны совпасть.
for f in work/reference_R{1,2}.fastq.gz; do
  zcat "$f" | awk 'END{print NR/4}'
done
```

## 3. Выравнивание на полный GRCh38

```bash
bwa mem -t "$T" -R '@RG\tID:EDU001\tSM:EDU001\tLB:EDU001\tPL:ILLUMINA' \
    "$REF" work/reference_R1.fastq.gz work/reference_R2.fastq.gz \
  | samtools sort -@ 4 -o work/reference.sorted.bam
samtools index work/reference.sorted.bam
samtools quickcheck -v work/reference.sorted.bam
samtools flagstat work/reference.sorted.bam > work/reference.flagstat.txt
samtools stats work/reference.sorted.bam > work/reference.stats.txt
samtools depth -aa -b "$TARGETS" work/reference.sorted.bam > work/reference.depth.tsv
```

Не выравнивать на `amplicons.fa`: нужна геномная система координат. Не запускать обычный markdup для этой модели без UMI: одинаковые координаты начала и конца ожидаемы. Не выполнять BQSR для первого чистого синтетического теста. Для глубины `samtools depth` считает риды; для учёта перекрытия mates см. `samtools depth -s` и отличия от pileup. Проверить IGV и покрытие каждого планируемого локуса ещё до внесения вариантов.

## 4. Подготовить truth set

Создать `truth/requested.vcf` с геномными координатами, REF, ALT и заданным VAF. Использовать явно заданные синтетические параметры, а не данные реального пациента. VAF сам по себе не доказывает клональность, фазу или биаллельную инактивацию. Для будущего прямого внесения вариантов использовать нормализованные биваллельные записи с явными аллелями A/C/G/T.

Шапка VCF (после неё вписать записи; разделитель — табуляция, не пробелы):

```vcf
##fileformat=VCFv4.2
##INFO=<ID=VAF,Number=1,Type=Float,Description="Requested variant allele fraction">
#CHROM    POS    ID    REF    ALT    QUAL    FILTER    INFO
```

Добавить `##contig` для используемых хромосом из `.fai` перед строкой `#CHROM`. Проверить REF и нормализовать повторы:

```bash
bcftools norm -f "$REF" -c e -m -any truth/requested.vcf -Ou \
  | bcftools sort -Ov -o truth/requested.normalized.vcf
# REF mismatch — остановка, а не исправление референсного аллеля вслепую.
# Проверка: геномная позиция варианта попадает в BED; для инделов отдельно
# проверить покрытие обоих флангов (включая anchor) и расположение праймеров.
```

В гомополимере HGVS (3'-правило) и VCF (left alignment) могут обозначать один вариант разными координатами. Для BAMSurgeon использовать геномные аллели. Сверять нормализованные VCF и последовательность, а не только POS.

## 5. Внесение вариантов — экспериментальный путь через BAMSurgeon

**В разработке:** прямое внесение SNV/indel в матрицу до формирования R1/R2. Функция `apply_variant()` уже проверена отдельно, однако CLI `--variants` ещё не существует. Планируемая модель сохраняет границы ампликона и рассчитывает длину ридов из изменённой молекулы.

Ниже — проверенный на искусственном референсе экспериментальный путь через BAMSurgeon 1.4.1. Он не гарантирует сохранения точных праймерных границ при инделах. Единый новый CLI BAMSurgeon в этом окружении не проверен и не является частью текущего протокола.

Форматы файлов из документации (без заголовков):

```text
SNV:    chrom  start  end  vaf  altbase
INDEL:  chrom  start  end  vaf  INS|DEL  [seq]
```

Это BED-подобные форматы. В проверенном smoke test версии 1.4.1 для DEL длина удаления равнялась end-start; для INS нужен вставляемый фрагмент. Не переносить POS из VCF напрямую. Особенности точки вставки и выбора позиции SNV сверить с документацией/кодом конкретной версии и маленьким тестом, затем проверить truth VCF. Варианты на близких позициях лучше добавлять по одному, чтобы не потерять предыдущую мутацию при замене ридов.

```bash
PICARD_JAR="$CONDA_PREFIX/share/picard-3.5.0-1/picard.jar"
test -f "$PICARD_JAR"  # при необходимости изменить путь
addsnv.py -v truth/snvs.tsv \
    -f work/reference.sorted.bam -r "$REF" \
    -o work/snv.bam --aligner mem \
    --alignerthreads 2 --picardjar "$PICARD_JAR" \
    -p 1 --mindepth 10 --seed 42 2>&1 | tee work/addsnv.log
samtools sort -@ 4 -o work/snv.sorted.bam work/snv.bam
samtools index work/snv.sorted.bam
samtools quickcheck -v work/snv.sorted.bam

# Вход — именно отсортированный индексированный BAM с SNV!
addindel.py -v truth/indels.tsv \
    -f work/snv.sorted.bam -r "$REF" \
    -o work/with_indels.bam --aligner mem \
    --alignerthreads 2 --picardjar "$PICARD_JAR" \
    -p 1 --mindepth 10 --seed 43 2>&1 | tee work/addindel.log

# Вход — именно результат addindel, а не промежуточный SNV BAM!
samtools sort -@ 4 -o results/EDU001.sorted.bam work/with_indels.bam
samtools index results/EDU001.sorted.bam
```

Если нет SNV или INDEL — пропустить соответствующий шаг и передавать последний успешный sorted BAM. `-p 1` — для отладки. `--seed` — управляемая случайность. `--mindepth 10` — нижний порог. `--maxdepth` может ограничивать spike-in при высокой ампликоновой глубине (в текущей документации default 2000); проверить help и лог. `--ignorepileup` из старых заметок отключает часть проверок pileup, не добавлять по умолчанию, использовать только после анализа причины отказа. Аналогично не обходить проверки `--force`/`--insane` без разбора. Сохранять логи и truth VCF обоих этапов. Проверить, что после INDEL все SNV сохранились.

### Повторное выравнивание в BAMSurgeon

В MimicSeq используется BAMSurgeon 1.4.1 с параметром `--aligner mem`.

При таком режиме BAMSurgeon:

1. Извлекает и модифицирует риды в области целевого варианта.

2. Преобразует временный BAM в interleaved FASTQ через Picard SamToFastq.

3. Повторно выравнивает риды с помощью BWA-MEM.

4. Формирует итоговый BAM с внесёнными вариантами.

Для работы необходимо указать путь к Picard JAR через `--picardjar`.

Протестированная комбинация зависимостей:

- BAMSurgeon 1.4.1

- BWA 0.7.17

- Picard 3.5.0

- OpenJDK 22.0.1

- pysam 0.22.1

- Python 3.11.9

### Ограничение BWA-MEM / BAMSurgeon для ампликонов (06.12.2026)

Искусственная панель: четыре ампликона длиной 221 bp, PE150, 200 пар на ампликон. Внесены INS 15%, SNV 30%, DEL 20% и гомополимерная DEL 25%. Для обычной делеции все 80 ALT-ридов потеряли флаг `PROPER_PAIR`, хотя MAPQ=60; TLEN изменился с 221 до 222. В логе BWA-MEM для этого повторного выравнивания квартили равнялись 220, SD=0, допустимый диапазон 220–220. При стандартном pileup делеция не обнаруживалась; с `-A` поддержка составила 80/400. После полного повторного выравнивания с искусственно заданным `bwa mem -I 221,5,241,201` все 1600 ридов имели PROPER_PAIR, и все четыре варианта обнаруживались без `-A` с заданными VAF. Эти параметры `-I` относятся только к тестовой панели, не переносить их на реальные панели.

Проверка проблемного локуса: `samtools flagstat`, CIGAR/FLAG/TLEN из `samtools view`, `samtools mpileup -A` и сравнение `bcftools mpileup` с/без `-A`. `-A` включает аномальные пары для диагностической проверки; это не универсальная настройка клинического calling. Эксперимент обосновывает дальнейшую разработку прямой модификации матриц для ампликонового режима.

## 6. Проверка итогового BAM и calling

```bash
BAM=results/EDU001.sorted.bam
samtools quickcheck -v "$BAM"
samtools flagstat "$BAM" > results/EDU001.flagstat.txt
samtools depth -aa -b "$TARGETS" "$BAM" > results/EDU001.depth.tsv
# Для одного локуса: REGION=chrN:START-END (1-based)
# samtools mpileup -f "$REF" -r "$REGION" -d 100000 "$BAM"
```

Открыть BAM+BAI в IGV с тем же hg38. Сверить четыре задуманных варианта, наличие alt reads, ориентации, фланги, DP, VAF, локальные изменения глубины. BAMSurgeon может не внести некоторые записи и получить VAF, отличный от запроса. Сравнить все запрошенные записи с фактическим truth VCF и наблюдаемыми аллелями. При расхождениях проверить CIGAR, флаги, покрытие и параметры pileup.

### 6.1 bcftools: быстрая независимая проверка

```bash
bcftools mpileup -Ou -f "$REF" -Q 20 -d 10000 -L 10000 \
    -a FORMAT/AD,FORMAT/DP -R "$TARGETS" "$BAM" \
  | bcftools call -mv -Oz -o results/EDU001.bcftools.vcf.gz
bcftools index -t results/EDU001.bcftools.vcf.gz
```

`-R` читает файл регионов; `-r` принимает строку вида chr17:100-200. Использовать именно BED, не Picard interval_list. `-d` — лимит глубины pileup, `-L` — предел средней глубины для indel calling; значения демонстрационные. `-Q` — минимальное качество основания. bcftools call — не соматический caller, может пропускать низкие VAF и выдавать условные диплоидные генотипы.

### 6.2 GATK Mutect2: для соматического tumor-only кейса

```bash
# Требуются индексы FASTA, словарь .dict и индекс BAM.
gatk --java-options '-Xmx8g' Mutect2 \
    -R "$REF" -I "$BAM" -L "$TARGETS" \
    --max-reads-per-alignment-start 0 \
    -O results/EDU001.unfiltered.vcf.gz
gatk FilterMutectCalls -R "$REF" \
    -V results/EDU001.unfiltered.vcf.gz \
    -O results/EDU001.mutect2.vcf.gz
```

`--max-reads-per-alignment-start 0` отключает downsampling по начальной координате — существенно для ампликонов. Проверить help локальной версии. Для клинического пайплайна отдельно нужны валидированные настройки, germline resource, PoN и прочие применимые шаги. Для первого учебного прогона оставить простой режим и посмотреть, почему варианты фильтруются, включая артефакты гомополимеров. Не объявлять FILTER=PASS вручную. HaplotypeCaller из старых заметок оставить для герминальных кейсов, не считать основным caller для соматики.

### 6.3 Нормализация и таблица VAF

```bash
bcftools norm -f "$REF" -c e -m -any results/EDU001.mutect2.vcf.gz \
    -Oz -o results/EDU001.normalized.vcf.gz
bcftools index -t results/EDU001.normalized.vcf.gz
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%DP\t%AD\t%AF]\n' \
    results/EDU001.normalized.vcf.gz > results/EDU001.variants.tsv
```

AF у Mutect2 — оценка caller, AD — число поддерживающих ридов по его модели; observed fraction по AD = ALT/(REF+ALT) для биваллельной записи. Сравнить requested VAF, фактическое pileup evidence и caller AF. У bcftools может не быть FORMAT/AF: использовать AD и DP. При пересекающихся mates методы подсчёта могут различаться.

## 7. Если нужны FASTQ именно с внесёнными вариантами

Исходные `reference_R1/R2` не содержат spike-ins! Из финального BAM можно получить новые парные FASTQ, а затем выровнять и вызвать варианты ещё раз. Это восстановленные из BAM риды, а не исходная машинная выдача. Некоторые риды могут быть потеряны/не иметь mate; сохранить их отдельно для контроля.

```bash
samtools collate -u -O "$BAM" \
  | samtools fastq -@ 4 -n -F 0x900 \
    -1 results/EDU001_R1.fastq.gz -2 results/EDU001_R2.fastq.gz \
    -0 work/EDU001_other.fastq.gz -s work/EDU001_singletons.fastq.gz -
```

Повторить шаги выравнивания и calling для этих FASTQ с отдельными именами. Проверить все четыре варианта после round-trip. Не раздавать студентам исходный reference FASTQ вместо мутированного.

## 8. Использование в учебных кейсах

Преподавателю: исходный truth set, параметры симуляции, результаты проверки и ключ кейса хранить отдельно. Студентам: финальный BAM/BAI (и при необходимости восстановленные мутированные FASTQ), VCF/аннотация, клиническая вводная. Не передавать truth VCF, логи и имена файлов, раскрывающие ответ. Пометить данные как синтетические.

Гомополимерные инделы сами по себе не создают валидный MSI-H профиль, не моделируют dMMR/HRD и не доказывают пассажирскую природу находок. Для учебной интерпретации MSI-H можно предоставить отдельным результатом; алгоритмическая детекция MSI потребует самостоятельной модели повторов и контролей.

Гибридизационный режим описывается отдельно в `educational_hybrid_germline_NGS_protocol.md` (under construction).

## Источники и статус проверки

- BAMSurgeon manual (текущая ветка): https://github.com/adamewing/bamsurgeon/blob/master/doc/Manual.md
- bedtools getfasta: https://bedtools.readthedocs.io/en/latest/content/tools/getfasta.html
- bcftools: https://samtools.github.io/bcftools/bcftools-man.html
- GATK Mutect2: https://gatk.broadinstitute.org/hc/en-us/articles/13832710384155-Mutect2

### Функциональные проверки на искусственной панели

- 4 ампликона по 221 bp, 800 пар PE150, 240 000 выровненных оснований на библиотеку.
- При отсутствии технических ошибок — 0 несовпадений; при `--error-rate 0.001` — 252 (0,105%); при `--ffpe-error-rate 0.01` — 1227 (0,511%); в комбинированной модели — 1452 (0,605%).
- В FFPE-only библиотеке спектр замен ограничен C>T/G>A; в 63 200 сравниваемых позициях перекрытия R1/R2 расхождений нет. В библиотеках с ошибками секвенирования — 162 расхождения.
- Регрессионный запуск `--sigma 0.7 --pairs 200 --seed 42` без ошибок: 477 пар (186, 127, 92, 72). TSV-отчёт восстановлен.
- `apply_variant()` и разбор координат: 17 тестов pytest прошли; четыре тестовых варианта успешно внесены в отдельные матрицы при ручной проверке функций.

```bash
# Из корня репозитория
PYTHONPATH=scripts python -m pytest tests/ -v
```

Полный прямой цикл генерации FASTQ с биологическими вариантами пока не реализован. Проверка на полноценной панели GRCh38 и на клиническом пайплайне предстоит. Функциональные результаты не являются клинической валидацией.
