# Синтетические NGS-данные для учебных клинических кейсов

Версия 1 • 06.12.2026 • Linux / Bash

Цель: получить полностью синтетические ампликоновые paired-end FASTQ, BAM и VCF на GRCh38, внести заданные SNV/indel с помощью BAMSurgeon и проверить их наличие. Не использовать данные реальных пациентов. Это учебная модель, а не валидированный симулятор клинической лаборатории.

## 0. Структура проекта и окружение

```text
educational_bam/
  simulate_amplicons.py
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

Зависимости: Python 3 (скрипт использует только стандартную библиотеку), bedtools, bwa, samtools, bcftools, BAMSurgeon; опционально GATK. Можно работать в существующих conda/mamba окружениях. Для базовых утилит при необходимости:

```bash
mamba create -n edu-ngs -c conda-forge -c bioconda python bedtools bwa samtools bcftools
mamba activate edu-ngs
```

BAMSurgeon может быть в отдельном окружении. Не обновлять без необходимости старое рабочее окружение. Проверить `addsnv.py -h`, `addindel.py -h`, `bamsurgeon --help` (если есть). Записать версию/commit и путь к исполняемому файлу. В новой документации описан единый CLI `bamsurgeon` с входным VCF, в старой версии используются два отдельных скрипта. Это альтернативы, не последовательные шаги.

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
python simulate_amplicons.py \
    --fasta work/amplicons.fa \
    --out work/reference \
    --read-length 150 \
    --pairs 200 \
    --error-rate 0.001 \
    --sigma 0 \
    --seed 42
```

- R1 и R2 берутся с противоположных концов молекулы, одна из двух ориентаций выбирается случайно. При необходимости под конкретный набор можно зафиксировать ориентацию в скрипте.
- `--pairs`: число пар на ампликон; 200 — стартовый пример, не обязательная глубина. `--sigma 0` — равномерное число пар, `--sigma 0.35` — вариабельность (логнормальная модель).
- `--error-rate 0.001`: 0.1% случайных замен (Q30); `0` — без ошибок, удобно для первого теста. Это не профиль реального секвенатора. Инделы будут внесены позже. Нет PCR stutter, FFPE-артефактов, UMI, GC bias, адаптеров и off-target ридов.
- Длина рида ограничена длиной ампликона. Если ампликон короче 150 nt, имитируются уже очищенные от адаптеров короткие риды. Если длина ампликона >300 nt, в середине остаётся непокрытая область (если нет другого ампликона).
- 200 пар дают ~200× на неперекрывающихся участках и ~400× сырых ридов в перекрытии mates; это не 400 независимых молекул. Перекрытия соседних ампликонов дополнительно увеличивают глубину.
- Файл `work/reference.amplicons.tsv` — количество пар для каждого ампликона. Уникальные имена ридов не содержат пациентских данных. Seed обеспечивает воспроизводимость содержимого FASTQ при неизменных параметрах и версии Python.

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

Создать `truth/requested.vcf` с настоящими геномными координатами, REF, ALT и заданным VAF. Для учебного кейса нужны BRAF V600E (SNV), две независимые находки в BRCA1 и одна в ATM (если это инделы в гомополимерах, внести как indel). Точные позиции BRCA1/ATM не предоставлены; не придумывать их. VAF выбирать самостоятельно для синтетического случая, а не копировать клинический образец. Например, стартовать с 0.20–0.35, затем проверить наблюдаемые значения. VAF сам по себе не доказывает клональность, фазу или биаллельную инактивацию.

Шапка VCF (после неё вписать записи; разделитель — табуляция, не пробелы):

```vcf
##fileformat=VCFv4.2
##INFO=<ID=VAF,Number=1,Type=Float,Description="Requested variant allele fraction">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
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

## 5. Внесение вариантов — выбрать один из двух путей

### A. Новый CLI BAMSurgeon (если установлен и поддерживает VCF)

```bash
bamsurgeon -v truth/requested.normalized.vcf \
    -f work/reference.sorted.bam -r "$REF" \
    -o work/with_variants.bam --aligner mem \
    -p 1 --mindepth 10 --seed 42 2>&1 | tee work/spikein.log
samtools sort -@ 4 -o results/EDU001.sorted.bam work/with_variants.bam
samtools index results/EDU001.sorted.bam
```

Параметры по руководству текущей ветки. Если `bamsurgeon --help` отсутствует или отличается, использовать путь B. Сохранять generated truth VCF и логи. Не считать, что все запрошенные варианты успешно внесены, пока это не проверено. Если варианты попадают в один ампликон/одни и те же риды, проверять совместное присутствие и при необходимости вносить последовательно с отдельной проверкой фазы. Нельзя считать независимое внесение вариантов симуляцией заданного гаплотипа.

### B. Старый рабочий BAMSurgeon: addsnv.py → addindel.py

Форматы файлов из документации (без заголовков):

```text
SNV:    chrom  start  end  vaf  altbase
INDEL:  chrom  start  end  vaf  INS|DEL  [seq]
```

Это BED-подобные форматы. Для DEL в версии 1.3 длина удаления равна end-start; для INS нужен вставляемый фрагмент. Не переносить POS из VCF напрямую. Особенности точки вставки и выбора позиции SNV сверить с документацией/кодом конкретной версии и маленьким тестом, затем проверить truth VCF. Для примеров конкретных координат безопаснее использовать новый VCF-интерфейс. Варианты на близких позициях лучше добавлять по одному, чтобы не потерять предыдущую мутацию при замене ридов.

```bash
addsnv.py -v truth/snvs.tsv \
    -f work/reference.sorted.bam -r "$REF" \
    -o work/snv.bam --aligner mem \
    -p 1 --mindepth 10 --seed 42 2>&1 | tee work/addsnv.log
samtools sort -@ 4 -o work/snv.sorted.bam work/snv.bam
samtools index work/snv.sorted.bam
samtools quickcheck -v work/snv.sorted.bam

# Вход — именно отсортированный индексированный BAM с SNV!
addindel.py -v truth/indels.tsv \
    -f work/snv.sorted.bam -r "$REF" \
    -o work/with_indels.bam --aligner mem \
    -p 1 --mindepth 10 --seed 43 2>&1 | tee work/addindel.log

# Вход — именно результат addindel, а не промежуточный SNV BAM!
samtools sort -@ 4 -o results/EDU001.sorted.bam work/with_indels.bam
samtools index results/EDU001.sorted.bam
```

Если нет SNV или INDEL — пропустить соответствующий шаг и передавать последний успешный sorted BAM. `-p 1` — для отладки. `--seed` — управляемая случайность. `--mindepth 10` — нижний порог. `--maxdepth` может ограничивать spike-in при высокой ампликоновой глубине (в текущей документации default 2000); проверить help и лог. `--ignorepileup` из старых заметок отключает часть проверок pileup, не добавлять по умолчанию, использовать только после анализа причины отказа. Аналогично не обходить проверки `--force`/`--insane` без разбора. Сохранять логи и truth VCF обоих этапов. Проверить, что после INDEL все SNV сохранились.

## 6. Проверка итогового BAM и calling

```bash
BAM=results/EDU001.sorted.bam
samtools quickcheck -v "$BAM"
samtools flagstat "$BAM" > results/EDU001.flagstat.txt
samtools depth -aa -b "$TARGETS" "$BAM" > results/EDU001.depth.tsv
# Для одного локуса: REGION=chrN:START-END (1-based)
# samtools mpileup -f "$REF" -r "$REGION" -d 100000 "$BAM"
```

Открыть BAM+BAI в IGV с тем же hg38. Сверить четыре задуманных варианта, наличие alt reads, ориентации, фланги, DP, VAF, локальные изменения глубины. BAMSurgeon может не внести некоторые записи и получить VAF, отличный от запроса. Для новой версии можно дополнительно использовать `scripts/validate_spikein.py` из исходников, указав фактический truth VCF, итоговый BAM, REF и исходный BAM (см. README). Это не заменяет сравнение всех запрошенных записей с итоговым VCF.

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

## 8. Учебный кейс «Много мутаций — много возможностей?»

Преподавателю: исходный truth set, параметры симуляции, результаты проверки и ключ кейса хранить отдельно. Студентам: финальный BAM/BAI (и при необходимости восстановленные мутированные FASTQ), VCF/аннотация, клиническая вводная. Не передавать truth VCF, логи и имена файлов, раскрывающие ответ. Пометить данные как синтетические.

MSI-H — отдельный результат учебного кейса. Три индела в гомополимерах сами по себе не создают валидный MSI-H профиль, не моделируют dMMR/HRD и не доказывают пассажирскую природу находок. Если цель — только клиническая интерпретация, дать MSI-H отдельной строкой дополнительного исследования. Если нужно обучать алгоритмической детекции MSI, потребуется отдельная модель панели MSI-локусов и распределений длин повторов, а также подходящие контроли.

## Приложение. Старые заметки: гибридизационная модель и герминальный calling

Сохранены как альтернативы, не нужны для текущей симуляции ампликонов.

```bash
bedtools getfasta -fi "$REF" -bed targets_500bp_merged.bed -fo regions.fa
wgsim -e 0.001 -d 275 -s 75 -N 100000 -1 150 -2 150 \
    -r 0 -R 0 -S 42 regions.fa hybrid_R1.fq hybrid_R2.fq
```

`-d` — средняя внешняя длина фрагмента, `-s` — SD, `-N` — всего пар, `-1/-2` — длины ридов, `-e` — ошибки, `-r` — частота случайных мутаций (0 отключает), `-R` — доля инделов среди них, `-S` — seed, `-X` — вероятность продолжения индела, `-A` — порог доли неоднозначных оснований, `-h` — haplotype mode. Короткие FASTA-регионы могут не вместить фрагменты: проверить распределение и фактический выход. wgsim не моделирует специфический профиль hybrid capture; это упрощение с произвольными фрагментами.

NEAT — другой симулятор из старых заметок. Конфигурация сохранена в прежнем виде; точные названия параметров и CLI зависят от версии и здесь не проверены. Не использовать без `neat read-simulator --help` и проверки локального примера конфигурации.

```yaml
reference: /path/to/hg38.p14.fa
read_len: 151
fragment_mean: 290
fragment_st_dev: 50
target_bed: /path/to/targets.bed
coverage: 100
threads: 8
paired_ended: True
```

```bash
# Старый синтаксис NEAT из заметок:
# mamba create -n neat -c conda-forge -c bioconda neat
# mamba activate neat
# neat read-simulator -c neat_config.yml -o /path/to/output_prefix
```

Picard/GATK interval_list (если инструмент требует этот формат):

```bash
gatk BedToIntervalList --INPUT "$TARGETS" \
  --OUTPUT work/targets.interval_list \
  --SEQUENCE_DICTIONARY "${REF%.*}.dict" --UNIQUE true --SORT true
# Для GATK можно также использовать BED непосредственно.
gatk --java-options '-Xmx8g' HaplotypeCaller -R "$REF" \
  -I "$BAM" -O results/EDU001.germline.vcf.gz -L work/targets.interval_list \
  --interval-padding 50 --native-pair-hmm-threads 8 --sample-ploidy 2
```

Герминальный caller здесь только для отдельного герминального сценария. Для соматического кейса см. Mutect2 выше. В старых заметках `bedtools sort -chrThenSizeA` сортировал по хромосоме и длине, а не по геномной позиции; для Picard порядок определяется словарём и `--SORT true`.

## Источники и статус проверки

- BAMSurgeon manual (текущая ветка): https://github.com/adamewing/bamsurgeon/blob/master/doc/Manual.md
- BAMSurgeon 1.3 addindel: https://github.com/adamewing/bamsurgeon/blob/1.3/bin/addindel.py
- bedtools getfasta: https://bedtools.readthedocs.io/en/latest/content/tools/getfasta.html
- bcftools: https://samtools.github.io/bcftools/bcftools-man.html
- GATK Mutect2: https://gatk.broadinstitute.org/hc/en-us/articles/13832710384155-Mutect2
- wgsim: https://github.com/samtools/samtools/blob/develop/misc/wgsim.c

Python-скрипт проверен на небольшом искусственном FASTA: две записи, 6 пар, корректный reverse complement, укорочение короткого ампликона. Полный протокол на реальном BED/референсе и локальной версии BAMSurgeon не запускался: эти входные файлы и окружение не предоставлены. Сначала выполнить smoke test на нескольких ампликонах и одном SNV/indel, затем масштабировать.
