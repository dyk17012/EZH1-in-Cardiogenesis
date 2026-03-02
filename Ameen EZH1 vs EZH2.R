library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)

# --- 1단계: 데이터 추출 및 Day 매핑 ---
message("Seurat 객체에서 데이터 추출 중...")
# EZH1, EZH2 발현량 추출
plot_data <- FetchData(invitro_obj, vars = c("EZH1", "EZH2"))

# 세포의 Stage 정보 가져오기 (Idents에 H1~H5가 설정되어 있다고 가정)
plot_data$Stage <- Idents(invitro_obj)

# H1~H5를 실제 배양일(Numeric Day)로 변환
plot_data <- plot_data %>%
  mutate(Day = case_when(
    Stage == "H1" ~ 0,
    Stage == "H2" ~ 2,
    Stage == "H3" ~ 5,
    Stage == "H4" ~ 15,
    Stage == "H5" ~ 30,
    TRUE ~ NA_real_
  )) %>%
  filter(!is.na(Day)) # 안전을 위해 매핑되지 않은 값 제거

# --- 2단계: 데이터 구조 변환 (그래프용 Long format) ---
plot_long <- plot_data %>%
  pivot_longer(cols = c("EZH1", "EZH2"),
               names_to = "Gene",
               values_to = "Expression") %>%
  mutate(Gene_Name = ifelse(Gene == "EZH1", "EZH1 (Guardian)", "EZH2 (Builder)"))

# --- 3단계: 통계 분석 (P-value 계산) ---
message("\n--- Day 0 vs Day 30 통계적 유의성 검정 ---")
# EZH1 증가 유의성 검정
day0_ezh1 <- plot_data %>% filter(Day == 0) %>% pull(EZH1)
day30_ezh1 <- plot_data %>% filter(Day == 30) %>% pull(EZH1)
pval_ezh1 <- t.test(day0_ezh1, day30_ezh1)$p.value
message(paste("EZH1 발현량 증가 (Day 0 vs 30) p-value:", signif(pval_ezh1, 3)))

# EZH2 감소 유의성 검정
day0_ezh2 <- plot_data %>% filter(Day == 0) %>% pull(EZH2)
day30_ezh2 <- plot_data %>% filter(Day == 30) %>% pull(EZH2)
pval_ezh2 <- t.test(day0_ezh2, day30_ezh2)$p.value
message(paste("EZH2 발현량 감소 (Day 0 vs 30) p-value:", signif(pval_ezh2, 3)))

# --- 4단계: 최종 시계열 선 그래프 생성 ---
message("\n그래프 렌더링 중...")
ggplot(plot_long, aes(x = Day, y = Expression, color = Gene_Name, fill = Gene_Name)) +
  # 데이터의 전반적인 추세를 보여주는 부드러운 곡선 (신뢰구간 포함)
  geom_smooth(method = "loess", alpha = 0.15, size = 1.2) +
  # 각 시점(Day)의 평균값을 굵은 점으로 표시
  stat_summary(fun = mean, geom = "point", size = 3.5, shape = 21, color = "black", stroke = 1) +
  theme_minimal() +
  scale_color_manual(values = c("EZH1 (Guardian)" = "#2c7bb6", "EZH2 (Builder)" = "#d7191c")) +
  scale_fill_manual(values = c("EZH1 (Guardian)" = "#2c7bb6", "EZH2 (Builder)" = "#d7191c")) +
  scale_x_continuous(breaks = c(0, 2, 5, 15, 30)) + # X축에 실제 측정일만 명확히 표시
  labs(title = "In Vitro Epigenetic Switch: EZH2 vs EZH1",
       subtitle = "Expression Dynamics During iPSC to Cardioid Differentiation",
       x = "Differentiation Day",
       y = "Normalized Expression",
       color = "Gene", fill = "Gene") +
  theme(axis.text.x = element_text(face = "bold", size = 12),
        plot.title = element_text(face = "bold", size = 14),
        legend.position = "bottom")
