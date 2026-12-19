# Shared helpers for event-study fusion tests. .es_difference() implements
# theta = D^{(2)}_ES beta directly from the paper's prose (Lemma
# event.study.sing.val.lem), independently of the inverse-transform matrix.
# (test-event-study-fusion-40.R keeps its own local copies of these helpers.)

.es_difference <- function(beta, first_inds, n_k, G) {
	theta <- numeric(length(beta))
	c1 <- first_inds[1]:(first_inds[1] + n_k[1] - 1L)
	theta[c1[1]] <- beta[c1[1]]
	if (n_k[1] >= 2L) {
		for (i in 2:n_k[1]) {
			theta[c1[i]] <- beta[c1[i]] - beta[c1[i] - 1L]
		}
	}
	if (G >= 2L) {
		for (k in 2:G) {
			for (e in 0:(n_k[k] - 1L)) {
				theta[first_inds[k] + e] <-
					beta[first_inds[k] + e] - beta[first_inds[k - 1L] + e]
			}
		}
	}
	theta
}

.es_setup <- function(G, T) {
	num_treats <- fetwfe:::getNumTreats(G = G, T = T)
	first_inds <- fetwfe:::getFirstInds(G = G, T = T)
	n_k <- c(diff(first_inds), num_treats - first_inds[G] + 1L)
	list(num_treats = num_treats, first_inds = first_inds, n_k = n_k)
}
