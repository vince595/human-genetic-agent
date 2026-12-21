FROM python:3.12-slim
WORKDIR /app
COPY pyproject.toml .
COPY hga hga
RUN pip install --no-cache-dir ".[server]" && useradd -m researcher && mkdir /data && chown researcher /data
USER researcher
ENV HGA_WORKSPACE=/data
ENTRYPOINT ["hga"]
CMD ["list"]
