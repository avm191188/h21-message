# Отчёт анализа сигнала

Источник: `message.wav`

- WAV: 9439408 отсчётов, 16000 Гц, вещественный

## Находки

- **[сильная] спектр.** Главная компонента 2000.000 Гц, превышение над шумом 80.5 дБ, ширина 0.244 Гц. Занятая полоса 1158.6…3840.1 Гц.
- **[сильная] демодуляция.** Модуляция: 2-FSK с паузами (несущая включается и выключается); символьная скорость 1000 символ/с; символов получено: 589962.
- **[сильная] язык Н-21.** Сигнал расшифрован как послание на языке Н-21: 12 страниц (49051 = 181 × 271), нераспознанных ячеек 0. Текст — h21_decoded.h21.
- **[сильная] энтропия.** Условная энтропия падает с 0.340 до 0.146 бит/символ при учёте 7 предыдущих символов: следующий символ заметно предсказуем по предыдущим — это не белый шум.
- **[сильная] сжатие.** LZMA сжимает поток до 0.013 от исходного, а перемешанный — только до 0.056: в потоке есть длинные повторы и порядок.
- **[сильная] повторы.** Поток совпадает сам с собой при сдвигах [6, 12, 18, 1, 24, 30] символов (z до 152): возможная длина кадра, строки растра или повтор всего послания.
- **[сильная] разделители и кадры.** Разделитель «серии символа 2 длиной ≥ 63» делит поток на 13 блоков; 12 из них длиной 49051 = 181 × 271 — произведение двух простых: вероятно, растр.
- **[сильная] разделители и кадры.** Разделитель «серии символа 2 длиной ≥ 64» делит поток на 13 блоков; 11 из них длиной 49051 = 181 × 271 — произведение двух простых: вероятно, растр.
- **[сильная] числа.** длины серий символа 1: с позиции 0 — 18 подряд идущих простых чисел [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]. Случайно такое не возникает: это маяк разумного происхождения.
- **[сильная] числа.** длины блоков (редкий символ 2 (849 раз)): с позиции 0 — 18 подряд идущих простых чисел [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]. Случайно такое не возникает: это маяк разумного происхождения.
- **[сильная] растр.** блок длиной 49051: при ширине 271 строки картинки похожи друг на друга (совпадение 0.948, z = 40; делитель длины; длина = произведение двух простых, приоритет над мелким периодом 12; длина = произведение двух простых). Картинка: demod_raster_0_271x181.png
- **[умеренная] разделители и кадры.** Разделитель «редкий символ 2 (849 раз)» делит поток на 30 блоков; 12 из них длиной 49051 = 181 × 271 — произведение двух простых: вероятно, растр.
- **[умеренная] растр.** блок длиной 49051, голосование 12 копий: при ширине 8 строки картинки похожи друг на друга (совпадение 0.994, z = 19; период автокорреляции). Картинка: demod_raster_3_8x6131.png
- **[умеренная] иерархия.** Грамматика Re-Pair: 131 правил, глубина вложенности 13 (у перемешанного потока 7); после сжатия 162 символов против 1074 — повторяющиеся «слова» вложены друг в друга.
- **[информация] ограничение.** Расшифровать произвольный сигнал невозможно гарантированно: он может быть зашифрован, сжат, аналоговым или бессмысленным. Ниже — что удалось установить объективно, с оценкой вероятности случайного совпадения.
- **[информация] заголовки.** Первый блок (518 символов) отличается по длине от основных — возможно, преамбула или маяк.

## Текст, расшифрованный как Н-21

```
PAGE
_ EQ #0
DOT EQ #1
DOT DOT EQ #2
DOT DOT DOT EQ #3
DOT DOT DOT DOT EQ #4
DOT DOT DOT DOT DOT EQ #5
DOT DOT DOT DOT DOT DOT EQ #6
DOT DOT DOT DOT DOT DOT DOT EQ #7
DOT DOT DOT DOT DOT DOT DOT DOT EQ #8
DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #9
DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #10
DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #11
DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #12
DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #13
DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #14
DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #15
DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #16
DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #17
DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #18
DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #19
DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT DOT EQ #20
PAGE
#1 PLUS #1 EQ #2
#2 PLUS #3 EQ #5
#7 PLUS #6 EQ #13
#5 MINUS #3 EQ #2
#13 MINUS #6 EQ #7
#3 TIMES #4 EQ #12
#7 TIMES #6 EQ #42
#12 DIV #4 EQ #3
#42 DIV #6 EQ #7
#2 POW #3 EQ #8
#2 POW #10 EQ #1024
.
#2 PLUS #2 EQ #4 _ YES
#2 PLUS #2 EQ #5 _ NO
#2 PLUS #2 NEQ #5 _ YES
#3 LT #5 _ YES
#5 LT #3 _ NO
#5 GT #3 _ YES
.
#2 PLUS Q EQ #5 _ Q EQ #3
#3 TIMES Q EQ #12 _ Q EQ #4
.
#1 DIV #2 EQ 0b0.1
#3 DIV #4 EQ 0b0.11
#5 DIV #4 EQ 0b1.01
#1 DIV #3 APPROX 0b0.0101010101
#3 MINUS #5 EQ MINUS #2
PAGE
#2 _ #3 _ #5 _ #7 _ #11 _ #13 _ #17 _ #19 _ #23
#29 _ #31 _ #37 _ #41 _ #43 _ #47
#53 _ #59 _ #61 _ #67 _ #71 _ #73
#79 _ #83 _ #89 _ #97 _ #101
#103 _ #107 _ #109 _ #113 _ #127
#131 _ #137 _ #139 _ #149 _ #151
.
#6 EQ #2 TIMES #3
#15 EQ #3 TIMES #5
#91 EQ #7 TIMES #13
#49051 EQ #181 TIMES #271
.
#1000000 APPROX #3906 TIMES #2 POW #8
#1000 APPROX #8 TIMES #2 POW #7
#1000000 APPROX #15 TIMES #2 POW #16
PAGE
FIG hydrogen 12
HYD TIMES TIM EQ #1
LEN DIV TIM EQ HYD TIMES LEN
.
SIGNAL EQ #9 DIV #8 TIMES HYD
#0 _ #1 EQ #2 POW #24 TIMES TIM
#1 MINUS #0 EQ HYD DIV #2 POW #24
PAGE
FIG atoms 7
ELEM #1 EQ HYD
.
A EQ #5 ELEM #1 PLUS #5 ELEM #6 PLUS #5 ELEM #7
T EQ #6 ELEM #1 PLUS #5 ELEM #6 PLUS #2 ELEM #7 PLUS #2 ELEM #8
G EQ #5 ELEM #1 PLUS #5 ELEM #6 PLUS #5 ELEM #7 PLUS #1 ELEM #8
C EQ #5 ELEM #1 PLUS #4 ELEM #6 PLUS #3 ELEM #7 PLUS #1 ELEM #8
SUGAR EQ #10 ELEM #1 PLUS #5 ELEM #6 PLUS #4 ELEM #8
PHOS EQ #4 ELEM #8 PLUS #1 ELEM #15
.
DNA EQ PHOS PLUS SUGAR PLUS A _ T _ G _ C
PAGE
FIG dna 14
A PLUS T _ G PLUS C _ YES
A PLUS G _ T PLUS C _ NO
HUMAN DNA APPROX #3054815472 TIMES A _ T _ G _ C
PAGE
FIG human 16
#7 TIMES LEN LT HUMAN LT #9 TIMES LEN
WE APPROX #8200000000 TIMES HUMAN
WE ARROW SIGNAL ARROW YOU
PAGE
FIG solar 12
STAR _ PLANET TIMES #8
EARTH EQ PLANET #3 _ WE
EARTH ARROW STAR APPROX #2640 TIMES #2 POW #28 LEN
YEAR APPROX #2548 TIMES #2 POW #44 TIM
STAR APPROX #3144 TIMES #2 POW #21 LEN
EARTH APPROX #3689 TIMES #2 POW #14 LEN
PAGE
FIG pulsars 26
STAR ARROW CENTER APPROX #130 TIMES #2 POW #63 LEN
PAGE
#1 PULSAR #8177918 TIM
_ #159 TIMES #2 POW #57 LEN _ MINUS #213 TIMES #2 POW #56 LEN
#2 PULSAR #4349061 TIM
_ #138 TIMES #2 POW #60 LEN _ MINUS #179 TIMES #2 POW #57 LEN
#3 PULSAR #23369836 TIM
_ #188 TIMES #2 POW #59 LEN _ #146 TIMES #2 POW #59 LEN
#4 PULSAR #7332425 TIM
_ #139 TIMES #2 POW #60 LEN _ #181 TIMES #2 POW #59 LEN
#5 PULSAR #5110518 TIM
_ #228 TIMES #2 POW #60 LEN _ #129 TIMES #2 POW #59 LEN
#6 PULSAR #6564606 TIM
_ #188 TIMES #2 POW #59 LEN _ #136 TIMES #2 POW #58 LEN
#7 PULSAR #6491448 TIM
_ #142 TIMES #2 POW #60 LEN _ #242 TIMES #2 POW #58 LEN
#8 PULSAR #11537669 TIM
_ #157 TIMES #2 POW #59 LEN _ #132 TIMES #2 POW #56 LEN
#9 PULSAR #5787508 TIM
_ #200 TIMES #2 POW #58 LEN _ #128 TIMES #2 POW #56 LEN
#10 PULSAR #7616358 TIM
_ #152 TIMES #2 POW #60 LEN _ #130 TIMES #2 POW #56 LEN
#11 PULSAR #4186089 TIM
_ #145 TIMES #2 POW #60 LEN _ MINUS #194 TIMES #2 POW #58 LEN
#12 PULSAR #2212717 TIM
_ #190 TIMES #2 POW #60 LEN _ MINUS #246 TIMES #2 POW #52 LEN
#13 PULSAR #22800955 TIM
_ #134 TIMES #2 POW #59 LEN _ MINUS #180 TIMES #2 POW #58 LEN
PAGE
FIG contact 16
YOU HELP WE Q
WE DANGER YOU _ NO
WE HELP YOU _ YES
PAGE
YOU SIGNAL ARROW EARTH Q
SIGNAL EQ #9 DIV #8 TIMES HYD
#0 _ #1 EQ #2 POW #24 TIMES TIM
.
YOU SIGNAL EQ #181 TIMES #271 _ YES
YOU SIGNAL EQ Q _ YES
.
WE ARROW SIGNAL ARROW YOU
YOU ARROW SIGNAL ARROW WE _ Q
YOU HELP WE Q
```

## Иллюстрации

- spectrum.png
- h21_page_01.png
- h21_page_02.png
- h21_page_03.png
- h21_page_04.png
- h21_page_05.png
- h21_page_06.png
- h21_page_07.png
- h21_page_08.png
- h21_page_09.png
- h21_page_10.png
- h21_page_11.png
- h21_page_12.png
- demod_symbols.png
- demod_raster_0_271x181.png
- demod_raster_1_12x4087.png
- demod_raster_2_1632x30.png
- demod_raster_3_8x6131.png
- demod_raster_4_12x4087.png
- demod_raster_5_10x4905.png
