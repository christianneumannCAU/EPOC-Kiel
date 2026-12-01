# Applying Holm-correction to all relevant p-values


# Mann-whitney U tests for neurophysiological correlats of trait fatigue
p <- c(0.004, 0.074)
p.adjust(p, method = "holm")

