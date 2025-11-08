FROM python:3.11-slim
WORKDIR /ui
COPY ui_app.py /ui/ui_app.py
RUN pip install --no-cache-dir streamlit requests pandas
EXPOSE 8501
ENV API=http://host.docker.internal:8000
CMD ["streamlit", "run", "ui_app.py", "--server.port", "8501", "--server.headless", "true"]

