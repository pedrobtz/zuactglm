# Doubles as "%.17g" text (#141). R's sprintf() gets the 16th and 17th
# digits wrong on Windows arm64, so the expected text is not R's: each row
# is a double given by its IEEE 754 bits and its "%.17g" text from Python
# 3 ('%.17g' % struct.unpack('>d', bytes.fromhex(bits))[0]).
known_doubles <- function() {
  data.frame(
    bits = c(
      "3fb999999999999a",
      "3ffcccccccccccce",
      "3ffccccccccccccc",
      "433fffffffffffff",
      "43300c671b1fffff",
      "0000000000000001",
      "3fd5555555555555",
      "beb0c6f7a0b5ed8d",
      "7e37e43c8800759c"
    ),
    text = c(
      "0.10000000000000001",
      "1.8000000000000003",
      "1.7999999999999998",
      "9007199254740991",
      "4517236603617279",
      "4.9406564584124654e-324",
      "0.33333333333333331",
      "-9.9999999999999995e-07",
      "1.0000000000000001e+300"
    )
  )
}

from_bits <- function(bits) {
  vapply(
    bits,
    function(b) {
      bytes <- as.raw(strtoi(substring(b, seq(1, 15, 2), seq(2, 16, 2)), 16L))
      readBin(rev(bytes), "double", size = 8L, endian = "little")
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

# A reference "%.17g", independent of every printf, R's included: the exact
# decimal value of each double, from integer arithmetic on base-10^7 limbs,
# rounded half to even to 17 significant digits and laid out as C's %g
# does. A double is m 2^e with m a whole number below 2^53; its exact value
# is m 2^e when e >= 0, and m 5^-e with -e digits after the point when
# e < 0. Slow, so only for a few thousand values.
fmt17_ref <- function(x) {
  vapply(x, fmt17_ref_one, character(1), USE.NAMES = FALSE)
}

limbs_mul <- function(a, f) {
  p <- a * f # each limb below 10^7 times f below 10^7: exact in a double
  repeat {
    carry <- floor(p / 1e7)
    if (all(carry == 0)) break
    p <- c(p - carry * 1e7, 0) + c(0, carry)
    if (p[length(p)] == 0) p <- p[-length(p)]
  }
  p
}

fmt17_ref_one <- function(x) {
  stopifnot(is.finite(x))
  if (x == 0) return(if (1 / x < 0) "-0" else "0")
  neg <- x < 0
  m <- abs(x)
  e <- 0
  while (m != floor(m)) {
    m <- m * 2
    e <- e - 1
  }
  while (m >= 2^53) {
    m <- m / 2
    e <- e + 1
  }
  limbs <- c(m %% 1e7, floor(m / 1e7) %% 1e7, floor(m / 1e14))
  frac <- 0
  if (e >= 0) {
    while (e > 0) {
      k <- min(e, 23)
      limbs <- limbs_mul(limbs, 2^k)
      e <- e - k
    }
  } else {
    frac <- -e
    left <- -e
    while (left > 0) {
      k <- min(left, 10)
      limbs <- limbs_mul(limbs, 5^k)
      left <- left - k
    }
  }
  while (length(limbs) > 1 && limbs[length(limbs)] == 0) limbs <- limbs[-length(limbs)]
  top <- length(limbs)
  digits <- paste0(
    sprintf("%d", as.integer(limbs[top])),
    paste(sprintf("%07d", as.integer(rev(limbs[-top]))), collapse = "")
  )
  n <- nchar(digits)
  exp10 <- n - 1 - frac
  d <- as.integer(strsplit(digits, "")[[1]])
  if (n > 17) {
    head <- d[1:17]
    tail <- d[-(1:17)]
    up <- tail[1] > 5 || (tail[1] == 5 && (any(tail[-1] > 0) || head[17] %% 2 == 1))
    if (up) {
      i <- 17
      while (i >= 1 && head[i] == 9) {
        head[i] <- 0
        i <- i - 1
      }
      if (i == 0) {
        head <- c(1, rep(0, 16))
        exp10 <- exp10 + 1
      } else {
        head[i] <- head[i] + 1
      }
    }
    d <- head
  } else {
    d <- c(d, rep(0, 17 - n))
  }
  sig <- paste(d, collapse = "")
  strip <- function(s) sub("\\.$", "", sub("0+$", "", s))
  out <- if (exp10 < -4 || exp10 >= 17) {
    mant <- strip(paste0(substr(sig, 1, 1), ".", substr(sig, 2, 17)))
    sprintf("%se%s%02d", mant, if (exp10 < 0) "-" else "+", as.integer(abs(exp10)))
  } else if (exp10 >= 0) {
    strip(paste0(substr(sig, 1, exp10 + 1), ".", substr(sig, exp10 + 2, 17)))
  } else {
    strip(paste0("0.", strrep("0", -exp10 - 1), sig))
  }
  if (neg) paste0("-", out) else out
}
