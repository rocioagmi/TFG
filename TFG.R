# ===============================================
# LIBRERÍAS
# ===============================================
library(httr)
library(jsonlite)
library(svDialogs)
library(DT)
library(readr)
library(ShortRead)
library(dada2)
library(rmarkdown)


# ================================================
# CARGA DE FUNCIONES
# ================================================
source("FUNC/busquedaHibrida.R")
source("FUNC/filtradoBusqueda.R")
source("FUNC/mostrarTabla.R")
source("FUNC/descargarMuestras.R")
source("FUNC/informeCalidad.R")
source("FUNC/filtrarMuestras.R")
source("FUNC/flujoTrabajoDada.R")
source("FUNC/procesarSecuencias.R")
source("FUNC/asignarTaxonomia.R")
source("FUNC/informeTaxonomia.R")


# ================================================
# BÚSQUEDA PROGRAMÁTICA (EBI/ENA)                 
# ================================================

query <- "(multiple sclerosis) OR MS OR RRMS OR SPMS OR PPMS OR (relapsing remitting) OR (primary progressive) OR (secondary progressive)"

muestras_totales <- busquedaHibrida(query, limit = 200000)

if (is.null(muestras_totales) || nrow(muestras_totales) == 0) {
  message("No se encontraron resultados para esta búsqueda.")
  stop()
}

# ------------------------------------------------
# FILTRADO DE RESULTADOS DE BÚSQUEDA
# ------------------------------------------------
respuesta_filtro <- dlg_message( 
  message = sprintf("Se encontraron %d estudios. ¿Deseas filtrarlos?", nrow(muestras_totales)),
  type = "yesno")$res

if (respuesta_filtro == "yes") {
  busqueda_filtrada <- filtrarBusqueda(muestras_totales)
} else {
  busqueda_filtrada <- muestras_totales
  cat("Usando todas los estudios sin filtrar.\n")
}

if (is.null(busqueda_filtrada) || nrow(busqueda_filtrada) == 0) {
  message("No quedan estudios después del filtrado.")
  stop()
}

# ---------------------------------------------------------------------------
# MUESTRA TABLA CON LOS RESULTADOS DE BÚSQUEDA FILTRADOS PARA SU SELECCIÓN
# ---------------------------------------------------------------------------
cat("Abriendo aplicación Shiny para explorar y descargar resultados.\n")

df_final <- mostrarTabla(busqueda_filtrada)


# ================================================
# DESCARGA DE LOS DATOS    
# ================================================

# ------------------------------------------------
# CREAR CARPETA PARA DATOS DE ENTRADA
# ------------------------------------------------
dir.create("INPUT/DATA", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------
# FUNCIÓN DE DESCARGA DE MUESTRAS
# ------------------------------------------------
muestras <- obtenerMuestras(df_final)

estudios_ids <- unique(muestras$study_accession)

for (estudio in estudios_ids) {
  df_estudio <- muestras %>% filter(study_accession == estudio)
  descargarMuestras(df_estudio, estudio_id = estudio)
}


# ================================================
# PREPROCESAMIENTO DE LOS DATOS
# ================================================

# Obtiene una lista ordenada con todos los estudios y sus muestras .fastq.gz

estudio_ids <- basename(list.dirs("INPUT/DATA", recursive = FALSE))
estudios <- list()

for (estudio in estudio_ids) {
  carpeta_estudio <- file.path("INPUT/DATA", estudio)
  muestras_estudio <- sort(list.files(carpeta_estudio, 
                                      pattern = "\\.fastq\\.gz$",
                                      full.names = TRUE))
  if(any(grepl("_R1", muestras_estudio))){
    muestra_R1 <- muestras_estudio[grepl("_R1", muestras_estudio)]
    muestra_R2 <- muestras_estudio[grepl("_R2", muestras_estudio)]
  } else if (any(grepl("_1\\.fastq", muestras_estudio))){
    muestra_R1 <- muestras_estudio[grepl("_1\\.fastq", muestras_estudio)]
    muestra_R2 <- muestras_estudio[grepl("_2\\.fastq", muestras_estudio)]
  } else {
    stop("No se reconoce el patrón de nomenclatura de los archivos.")
  }
  
  estudios[[estudio]] <- list(R1 = muestra_R1, R2 = muestra_R2)
}

# -------------------------------------------------
# INFORME DE CALIDAD DE SECUENCIACIÓN              
# -------------------------------------------------

# Genera informe de calidad para cada estudio

estudio <- names(estudios)[1]
#1 <- "PRJEB34168"
#2 <- "PRJNA875026"

muestras <- estudios[[estudio]]

datos_qa <- informeCalidad(estudio_id = estudio, 
               muestras = muestras,
               etapa = "prefiltrado",
               umbral_calidad = 20,
               umbral_ee = 2)

# ------------------------------------------------
# FILTRADO DE CALIDAD CON DADA2                   
# ------------------------------------------------
propuesta <- proponerParametros(datos_qa, umbral_calidad = 20)
parametros <- confirmarParametros(propuesta, interactivo = TRUE)
resultado_filtrado <- filtrarMuestras(muestras, parametros, estudio)


# Lista todos los archivos filtrados generados para el estudio actual

dir_filtrado <- file.path("OUTPUT", estudio, "FILTRADO")
listadoFiltrado <- sort(list.files(dir_filtrado, pattern = "\\.fastq\\.gz$",
                                   full.names = TRUE))

if(any(grepl("_R1", listadoFiltrado))){
  fR1 <- listadoFiltrado[grepl("_R1", listadoFiltrado)]
  fR2 <- listadoFiltrado[grepl("_R2", listadoFiltrado)]
} else if (any(grepl("_1\\.fastq", listadoFiltrado))){
  fR1 <- listadoFiltrado[grepl("_1\\.fastq", listadoFiltrado)]
  fR2 <- listadoFiltrado[grepl("_2\\.fastq", listadoFiltrado)]
} else {
  stop("No se reconoce el patrón de nomenclatura de los archivos.")
}

# -------------------------------------------
# INFORME DE CALIDAD POST FILTRADO
# -------------------------------------------

# Reutiliza funciones para evaluar mejora tras filtrado
muestras_filtradas <- list(R1 = fR1, R2 = fR2)

datos_qa_post <- informeCalidad(estudio_id = estudio,
                                muestras = muestras_filtradas,
                                etapa = "postfiltrado",
                                umbral_calidad = 20,
                                umbral_ee = 2)


# ===========================================
# PROCESAMIENTO DE LOS DATOS 
# ===========================================

# -------------------------------------------
# FLUJO PRINCIPAL DADA2
# -------------------------------------------

# Procesa lecturas filtradas y devuelve la tabla de conteos de secuencias
resultado <- flujoTrabajoDada(muestras_filtradas$R1, muestras_filtradas$R2, estudio)


# --------------------------------------------------------------------
# CONSTRUCCIÓN DE LA TABLA DE SECUENCIAS Y ELIMINACIÓN DE QUIMERAS
# --------------------------------------------------------------------
tabSinQuim <- procesarSecuencias(resultado$union, estudio)


# ------------------------------------------
# ASIGNACIÓN TAXONÓMICA
# ------------------------------------------

# Aplica asignación taxonómica a la tabla sin quimeras
asignarTaxonomia(tabSinQuim, estudio)


# -----------------------------------------
# INFORME TAXONOMÍA
# -----------------------------------------
extraerDatos(estudio_id = "PRJEB34168",
             union = readRDS("OUTPUT/PRJEB34168/RDS/union.Rds"),
             tabSinQuim = readRDS("OUTPUT/PRJEB34168/RDS/tabSinQuim.Rds"),
             taxa = readRDS("OUTPUT/PRJEB34168/TAXONOMIA/taxonomia.Rds"),
             seqtab = readRDS("OUTPUT/PRJEB34168/RDS/seqtab.Rds"))
informeTaxonomia("PRJEB34168")

extraerDatos(estudio_id = "PRJNA875026",
             union = readRDS("OUTPUT/PRJNA875026/RDS/union.Rds"),
             tabSinQuim = readRDS("OUTPUT/PRJNA875026/RDS/tabSinQuim.Rds"),
             taxa = readRDS("OUTPUT/PRJNA875026/RDS/taxonomia.Rds"),
             seqtab = readRDS("OUTPUT/PRJNA875026/RDS/seqtab.Rds"))
informeTaxonomia("PRJNA875026")