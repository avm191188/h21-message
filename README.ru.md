# Н-21 — язык, послание, конвертер и анализатор сигналов

Что здесь лежит:

| Путь | Что это |
|---|---|
| `SPEC.md` | Спецификация языка, канала, послания, источники данных, результаты проверок |
| `message/` | Готовое послание: `message.h21` (текст), `pages/` и `message_all_pages.png` (картинки), `message_symbols.txt` (поток 0/1/_ с 3 копиями), `message_pages_bits.txt` (биты страниц), `message.wav` (звуковая модель), `alphabet.png` (43 глифа), `message_meta.json` (параметры передачи) |
| `code/h21/` | Python-пакет: конвертер (`python -m h21 …`) и анализатор (`python -m h21.analyzer …`) |
| `code/tests/` | Генератор 10 тестовых сигналов и автоматическая проверка анализатора |
| `h21_code.zip` | Весь код одним архивом |
| `analyzer_tests/signals/` | Тестовые сигналы (seed 2026) и `expected.json` с их содержимым |
| `analyzer_tests/reports/` | Отчёты анализатора по каждому тестовому сигналу (`report.md`, картинки) и `test_results.json` |
| `beacon_help/` | Маячок HELP: маяк из простых чисел + одна страница со словом HELP, 10 копий (дополнение к посланию) |
| `blind_test/` | Слепая проверка послания ИИ-агентами без описания языка и итоги (`COMPARISON.md`) |
| `message_v1_before_help/`, `message_v2_help_7x6/`, `message_v3_help_give_take/`, `message_v4_help_lift_on_shoulders/`, `message_v5_help_lift_side/` | Прежние версии послания (до примера HELP, с примером 7×6, с примером «дали / отняли», с рисунком «на плечах», с рисунком «поднимает рядом») |
| `analyzer_full_message/` | Отчёт анализатора, который вслепую принял `message.wav` и расшифровал все 12 страниц |

## Быстрый старт

Нужен Python 3.11+ и пакеты `numpy scipy pillow`.

```
cd code
python -m h21 build --out ../my_message        # собрать послание
python -m h21 decode ../message/message.wav    # расшифровать звук обратно в текст
python -m h21 check                            # самопроверка (алфавит, шум, ошибки)
python -m h21.analyzer ../message/message.wav --out report   # анализ неизвестного сигнала
python tests/make_test_signals.py signals 2026 # тестовые сигналы
python tests/run_analyzer_tests.py signals reports
```

Свой текст: напишите файл `.h21` (формат — в `SPEC.md`, раздел 6) и выполните
`python -m h21 encode my.h21 --out out`.

Все данные в послании реальные, с источниками в `SPEC.md` и `code/h21/constants.py`.
Страница про астероид из послания убрана.
