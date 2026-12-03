# ldsc_fast, built from source. From the repository root:
#   docker build -f container/Dockerfile -t ldsc_fast .
#   docker run --rm -v "$PWD":/data -w /data ldsc_fast --h2 trait.sumstats.gz --ref-ld-chr ld/base. --w-ld-chr ld/w. --out trait
FROM rust:1-bookworm AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock ./
COPY src ./src
# selftest has a few bundled calls compiled in
COPY tests/golden ./tests/golden
RUN cargo build --release --locked

FROM debian:bookworm-slim
COPY --from=build /src/target/release/ldsc_fast /usr/local/bin/ldsc_fast
ENTRYPOINT ["ldsc_fast"]
