// Included by core.cpp inside the private prabhakar namespace.
inline void check_batch_limits(int first, int step, int cap, int mode, double seconds) {
    if (!(first>=64 && first<=cap && cap<=100000 && step>=1 && step<=100000 &&
          mode>=0 && mode<=2 && seconds>0 && seconds<=3600))
        Rcpp::stop("INVALID_INPUT: Bad numerical limits");
}
inline void account_batch_text(std::size_t& total, const std::string& value,
                               const std::string& error) {
    constexpr std::size_t max_bytes = 32u * 1024u * 1024u;
    if (value.size() > max_bytes - total ||
        error.size() > max_bytes - total - value.size())
        Rcpp::stop("RESOURCE_EXHAUSTED: split the high-precision batch");
    total += value.size() + error.size();
}

// Internal rational payloads may use larger limits. Report an exceeded
// public text limit only on the external batch paths, before evaluation.
inline bool read_batch_q(SEXP x, R_xlen_t i, Q& q) {
    return readq(x,i,q,true);
}
