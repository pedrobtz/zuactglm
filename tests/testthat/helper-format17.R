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
