# The tool is static files, so the image is just nginx. Build from the repository root; put the
# offline tables into static/flanks first (`make flanks`) or the image runs Ensembl-only:
#
#   make flanks && docker build -f deploy/Dockerfile -t pcr-tagging .
#   docker run -d -p 8080:80 pcr-tagging
#
# Logging: anonymised access log (see deploy/nginx-static.conf) goes to stdout, the crit-level error log to
# stderr; keep the container runtime's log retention at or below the 30 days the privacy statement promises
# (e.g. docker run --log-opt max-size=10m --log-opt max-file=3, or a log driver with a TTL).
#
# Analytics are off. To enable them, mount a config.json over /usr/share/nginx/html/config.json
# with {"ga_measurement_id": "G-XXXXXXXXXX"} (and adjust the consent text accordingly).
FROM nginx:1.27-alpine
COPY deploy/nginx-static.conf /etc/nginx/conf.d/default.conf
COPY static /usr/share/nginx/html
RUN chmod -R a+rX /usr/share/nginx/html && \
    sed -i 's|root /var/www/pcr-tagging;|root /usr/share/nginx/html;|; s|server_name .*;|server_name _;|; s|/var/log/nginx/pcr-tagging.access.log|/dev/stdout|; s|/var/log/nginx/pcr-tagging.error.log|/dev/stderr|' /etc/nginx/conf.d/default.conf
HEALTHCHECK --interval=30s --timeout=3s --start-period=5s \
  CMD wget -q -O /dev/null http://127.0.0.1/ || exit 1
