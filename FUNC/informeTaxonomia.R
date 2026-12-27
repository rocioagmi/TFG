
informeTaxonomia <- function(estudio_id, abrir_navegador = interactive()) {
  
  require(rmarkdown)
  
  timestamp <- format(Sys.time(), "%Y-%m-%d_%H-%M")
  
  directorio_salida <- file.path("OUTPUT", estudio_id, "REPORT", 
                                 paste0("InformeTaxonomia_", timestamp))
  dir.create(directorio_salida, recursive = TRUE, showWarnings = FALSE)
  
  cat(sprintf("Generando informe Rmarkdown"))
  archivoRmd <- construirRmd(estudio_id, directorio_salida)
  
  rmarkdown::render(archivoRmd, quiet = TRUE, output_file = "informe_taxonomia.html",
                    knit_root_dir = getwd())
  
  ruta <- file.path(directorio_salida, "informe_taxonomia.html")
  if (abrir_navegador) browseURL(ruta)
  
  cat("Informe disponible en:", ruta, "\n")
  return(directorio_salida)
}


extraerDatos <- function(estudio_id, union, tabSinQuim, filtrado = NULL, 
                         dadaR1 = NULL, dadaR2 = NULL, taxa = NULL, seqtab = NULL){
  require(dada2)
  
  if (!exists("clasificarEtiqueta", mode = "function")) {
    stop("clasificarEtiqueta() no está cargada. Ejecuta source (\"DescargarMuestras.R\") ",
         "y vuelve a intentarlo.")
  }
  
  nombre <- function(x) sub("^((HC|MS)_)?([^_]+).*$", "\\1\\3", basename(x))
  
  contadorLecturas <- function(entrada) {
    if (inherits(entrada, "dada") || inherits(entrada, "data.frame")) {
      entrada <- list(entrada)
    }
    conteos <- vapply(entrada, function(x) sum(getUniques(x)), numeric(1))
    names(conteos) <- names(entrada)
    return(conteos)
  }
  
  if (!is.null(filtrado)) {
    ids <- nombre(rownames(filtrado))
    if (anyDuplicated(ids) > 0) {
      warning(sprintf("%s - Se han encontrado identificadores duplicados: %s",
        estudio_id, paste(unique(ids[duplicated(ids)]), collapse = ", ")))
    }
    muestras <- sort(unique(ids))
  } else {
    muestras <- sort(rownames(tabSinQuim))
  }
  
  tabla <- data.frame(Muestra = muestras, stringsAsFactors = FALSE)
  
  if (!is.null(filtrado)) {
    postFiltrado <- as.numeric(filtrado[, 2])
    names(postFiltrado) <- ids
    tabla$PostFiltrado <- postFiltrado[muestras]
  }
  
  if (!is.null(dadaR1)) tabla$DenoisingR1 <- contadorLecturas(dadaR1)[muestras]
  if (!is.null(dadaR2)) tabla$DenoisingR2 <- contadorLecturas(dadaR2)[muestras]
  
  tabla$Ensambladas <- contadorLecturas(union)[muestras]
  
  sinQuimeras <- rowSums(tabSinQuim)
  tabla$SinQuimeras <- sinQuimeras[muestras]
  
  if (!is.null(filtrado)) {
    vacias <- !is.na(tabla$PostFiltrado) & tabla$PostFiltrado == 0
    columnas_posteriores <- setdiff(names(tabla), c("Muestra", "PostFiltrado"))
    tabla[vacias, columnas_posteriores] <- 0
  }
  
  abundancias <- colSums(tabSinQuim)
  
  tabla_a <- c(nASVs = length(abundancias),
               lecturas = sum(abundancias),
               medianaASV = median(abundancias),
               pctASV10 = 100 * mean(abundancias >= 10))
  
  if (!is.null(seqtab)) {
    nASVsAntes <- ncol(seqtab)
    lecturasAntes <- sum(seqtab)
    nASVsQuimeras <- nASVsAntes - tabla_a[["nASVs"]]
    
    resumenQuimeras <- c(nASVsAntes = nASVsAntes,
                         nASVsQuimeras = nASVsQuimeras,
                         pctASVsQuimeras = 100 * nASVsQuimeras / nASVsAntes,
                         lecturasAntes = lecturasAntes,
                         pctLecturasConservadas = 100 * tabla_a[["lecturas"]] / lecturasAntes)
  }
  
  longitudes <- nchar(colnames(tabSinQuim))
  
  asvPorLongitud <- table(longitudes)
  lecturasPorLongitud <- tapply(abundancias, longitudes, sum)
  
  tabla_b <- data.frame(longitud = as.integer(names(asvPorLongitud)),
                        nASVs = as.integer(asvPorLongitud),
                        lecturas = as.numeric(lecturasPorLongitud[names(asvPorLongitud)]),
                        stringsAsFactors = FALSE)
  
  tabla_b <- tabla_b[order(tabla_b$longitud), ]
  rownames(tabla_b) <- NULL
  
  tabla_b$pctASVs <- 100 * tabla_b$nASVs / tabla_a[["nASVs"]]
  tabla_b$pctLecturas <- 100 * tabla_b$lecturas / tabla_a[["lecturas"]]
  
  tabla_b <- tabla_b[, c("longitud", "nASVs", "pctASVs", "lecturas", "pctLecturas")]
  
  modaL <- tabla_b$longitud[which.max(tabla_b$nASVs)]
  
  riquezaObservada <- rowSums(tabSinQuim > 0)
  
  riquezaMuestra <- data.frame(muestra = rownames(tabSinQuim),
                               riqueza = as.integer(riquezaObservada),
                               stringsAsFactors = FALSE)
  rownames(riquezaMuestra) <- NULL
  
  tabla_c <- c(profundidad_mediana = median(sinQuimeras),
               profundidad_min = min(sinQuimeras),
               profundidad_max = max(sinQuimeras),
               riqueza_mediana = median(riquezaObservada),
               riqueza_min = min(riquezaObservada),
               riqueza_max = max(riquezaObservada))
  
  # Grupos de muestras
  grupo <- clasificarEtiqueta(rownames(tabSinQuim))
  
  gruposMuestra <- data.frame(muestra = rownames(tabSinQuim), grupo = grupo, 
                              stringsAsFactors = FALSE)
  rownames(gruposMuestra) <- NULL
  
  tabla_e <- NULL
  
  if (!is.null(taxa)) {
    nASVsTaxa <- nrow(taxa)
    asignadas <- colSums(!is.na(taxa))
    
    tabla_d <- data.frame(rango = names(asignadas),
                          nASVs = as.integer(asignadas),
                          pctASVs = 100 * as.numeric(asignadas) / nASVsTaxa,
                          stringsAsFactors = FALSE)
    rownames(tabla_d) <- NULL
    
    incrementos <- diff(tabla_d$nASVs)
    if (any(incrementos > 0)) {
      i <- which(incrementos > 0)
      warning(sprintf("%s - La cobertura taxonómica no decrece monótonamente: %s",
                      estudio_id,
                      paste(sprintf("%s - %s", tabla_d$rango[i], tabla_d$rango[i + 1]),
                            collapse = ", ")))
    }
  
    if (!setequal(rownames(taxa), colnames(tabSinQuim))) {
      warning(sprintf("%s - Las ASVs de la taxonomía no coinciden con las de la tabla de secuencias, por lo que se omite la composición taxonómica.",
                      estudio_id))
    } else {
      taxa <- taxa[colnames(tabSinQuim), , drop = FALSE]
      
      maxTaxones <- 12
      claveNA <- ".NOASIG"
      
      sinLecturas <- sinQuimeras == 0
      hayGrupos <- any(!is.na(grupo))
      sinGrupo <- if (hayGrupos) is.na(grupo) & !sinLecturas else rep(FALSE, length(grupo))
      incluidas <- !sinLecturas & !sinGrupo
      
      grupoComp <- if (hayGrupos) grupo else rep("Todas las muestras", length(grupo))
      grupoComp <- grupoComp[incluidas]
      grupos <- sort(unique(grupoComp))
      nGrupo <- as.integer(table(grupoComp)[grupos])
      
      if (sum(incluidas) == 0) {
        warning(sprintf("%s - No quedan muestras para la composición taxonómica.", estudio_id))
      } else {
        abundRel <- tabSinQuim[incluidas, , drop = FALSE] / sinQuimeras[incluidas]
        
        filas <- list()
        
        for (rango in colnames(taxa)) {
          etiqueta <- as.character(taxa[, rango])
          if (rango == "Species" && "Genus" %in% colnames(taxa)) {
            etiqueta <- ifelse(is.na(etiqueta), NA_character_,
                               paste(taxa[, "Genus"], etiqueta))
          }
          etiqueta[is.na(etiqueta)] <- claveNA
          
          aglomerada <- rowsum(t(abundRel), etiqueta, reorder = FALSE)
          
          medias <- matrix(0, nrow(aglomerada), length(grupos),
                           dimnames = list(rownames(aglomerada), grupos))
          for (g in grupos) {
            medias[, g] <- rowMeans(aglomerada[, grupoComp == g, drop = FALSE])
          }
          
          puntuacion <- rowMeans(medias)
          asignados <- setdiff(rownames(medias), claveNA)
          asignados <- asignados[puntuacion[asignados] > 0]
          asignados <- asignados[order(-puntuacion[asignados], asignados)]
          
          k <- min(length(asignados), maxTaxones)
          
          seleccionados <- asignados[seq_len(k)]
          restantes <- setdiff(asignados, seleccionados)
          
          otros <- colSums(medias[restantes, , drop = FALSE])
          if (claveNA %in% rownames(medias)) {
            noAsignado <- medias[claveNA, ]
          } else {
            noAsignado <- rep(0, length(grupos))
            names(noAsignado) <- grupos
          }
          
          incluirOtros <- sum(otros) > 0
          incluirNoAsig <- sum(noAsignado) > 0
          
          taxones <- c(seleccionados, 
                       if (incluirOtros) "Otros", if (incluirNoAsig) "No asignado")
          categorias <- c(rep("seleccionado", k), 
                          if (incluirOtros) "otros", if (incluirNoAsig) "noAsignado")
          valores <- rbind(medias[seleccionados, , drop = FALSE], 
                           if (incluirOtros) otros, if (incluirNoAsig) noAsignado)
          
          filas[[rango]] <- data.frame(rango = rango,
                                       taxon = rep(taxones, times = length(grupos)),
                                       categoria = rep(categorias, times = length(grupos)),
                                       orden = rep(seq_along(taxones), times = length(grupos)),
                                       grupo = rep(grupos, each = length(taxones)),
                                       n = rep(nGrupo, each = length(taxones)),
                                       nOtros = length(restantes),
                                       abundancia = 100 * as.vector(valores),
                                       stringsAsFactors = FALSE)
        }
        
        tabla_e <- do.call(rbind, filas)
        rownames(tabla_e) <- NULL
        
        parametrosComposicion <- c(maxTaxones = maxTaxones,
                                   excluidasVacias = sum(sinLecturas),
                                   excluidasSinGrupo = sum(sinGrupo))
      }
    }
  }
  
  datosInforme <- list(datos = tabla,
                       tabla_a = tabla_a,
                       tabla_b = tabla_b,
                       modaL = modaL,
                       tabla_c = tabla_c,
                       riquezaMuestra = riquezaMuestra,
                       gruposMuestra = gruposMuestra)
  
  if (!is.null(taxa)) {
    datosInforme$tabla_d <- tabla_d
    datosInforme$nASVsTaxa <- nASVsTaxa
  }
  
  if (!is.null(tabla_e)) {
    datosInforme$tabla_e <- tabla_e
    datosInforme$parametrosComposicion <- parametrosComposicion
  }
  
  if (!is.null(seqtab)) {
    datosInforme$resumenQuimeras <- resumenQuimeras
  }
  
  directorio_rds <- file.path("OUTPUT", estudio_id, "RDS")
  dir.create(directorio_rds, recursive = TRUE, showWarnings = FALSE)
  ruta <- file.path(directorio_rds, "datosInforme.Rds")
  saveRDS(datosInforme, ruta)
  
  faltan <- c("filtrado" = is.null(filtrado), 
              "denoisingR1" = is.null(dadaR1),
              "denoisingR2" = is.null(dadaR2))
  
  if (any(faltan)) {
    cat(sprintf("%s - Tabla incompleta: faltan los objetos de %s.\n", estudio_id, 
                paste(names(faltan)[faltan], collapse = ", ")))
  }
  
  return(ruta)
}


construirRmd <- function(estudio_id, directorio_salida) {
  
  archivoRmd <- file.path(directorio_salida, "informe_taxonomia.Rmd")
  
  Sys.setlocale("LC_TIME", "Spanish")
  fecha_informe <- format(Sys.time(), "%d de %B de %Y, %H:%M")
  
  contenido <- c(
    '---',
    'title: "Análisis de Microbioma Intestinal"',
    paste0('subtitle: "', estudio_id, '"'),
    paste0('date: "', fecha_informe, '"'),
    'output:',
    '  html_document:',
    '    theme: flatly',
    '    toc: true',
    '    toc_depth: 3',
    '    toc_float: true',
    '    number_sections: true',
    '---',
    '',
    '<style>',
    '#header { background-color: #E8F0F8; padding: 18px 22px; border-radius: 8px; margin-bottom: 25px; }',
    'h1.title { font-size: 28px; line-height: 1.2; color: #24476A; margin-top:0; }',
    'h3.subtitle { font-size: 24px; color: #456987; }',
    'h4.date { font-size: 13px; color: #456987; }',
    'h1 { font-size: 24px; }',
    'h2 { font-size: 20px; }',
    'h3 { font-size: 17px; }',
    'body { font-size: 14px; }',
    '</style>',
    '',
    '```{r setup, include = FALSE}',
    'knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE)',
    'library(dada2)',
    'library(ggplot2)',
    'library(knitr)',
    'library(kableExtra)',
    'library(DT)',
    '```',
    '',
    '```{r cargar-rds}',
    paste0('dir_datos <- "', file.path("OUTPUT", estudio_id, "RDS", "datosInforme.Rds"), '"'),
    '',
    'datos_ok <- file.exists(dir_datos)',
    '',
    'if (datos_ok) datosInforme <- readRDS(dir_datos)',
    '```',
    '',
    '# Trazabilidad de lecturas',
    '',
    'Lecturas que se conservan de cada muestra tras el procesado.',
    '',
    '```{r trazabilidad}',
    'if (!datos_ok || is.null(datosInforme$datos)) {',
    '  cat("Tabla de trazabilidad no disponible. Ejecuta `extraerDatos()` antes de generar el informe.")',
    '} else {',
    '  trazabilidad <- datosInforme$datos',
    '',
    '  etiquetas <- c(PostFiltrado = "Post filtrado",',
    '                 DenoisingR1 = "Denoising R1",',
    '                 DenoisingR2 = "Denoising R2",',
    '                 Ensambladas = "Ensambladas",',
    '                 SinQuimeras = "Sin quimeras")',
    '',
    '  col_presentes <- intersect(names(etiquetas), names(trazabilidad))',
    '  col_ausentes  <- setdiff(names(etiquetas), names(trazabilidad))',
    '',
    '  tabla <- trazabilidad[, c("Muestra", col_presentes), drop = FALSE]',
    '  colnames(tabla) <- c("Muestra", unname(etiquetas[col_presentes]))',
    '',
    '  datatable(tabla,',
    '            rownames = FALSE,',
    '            options = list(pageLength = 15, scrollX = TRUE)) %>%',
    '    formatCurrency(columns = seq(2, ncol(tabla)), currency = "", mark = ".", digits = 0)',
    '}',
    '```',
    '',
    '```{r trazabilidad-nota, results = "asis"}',
    'if (exists("col_ausentes") && length(col_ausentes) > 0) {',
    '  cat(sprintf("*Etapas sin datos: %s.*",',
    '              paste(unname(etiquetas[col_ausentes]), collapse = ", ")))',
    '}',
    '```',
    '',
    '---',
    '',
    '# Catálogo de ASVs',
    '',
    '## Tabla resumen',
    '',
    'Resumen del catálogo de ASVs (variantes de secuencia amplificada) una vez eliminadas las quimeras.',
    '',
    '```{r catalogo-asvs}',
    'if (!datos_ok || is.null(datosInforme$tabla_a)) {',
    '  cat("Resumen del catálogo no disponible. Ejecuta `extraerDatos()` antes de generar el informe.")',
    '} else {',
    '  catalogo <- datosInforme$tabla_a',
    '',
    '  entero  <- function(x) formatC(x, format = "f", digits = 0, big.mark = ".")',
    '  decimal <- function(x) formatC(x, format = "f", digits = 1,',
    '                                 big.mark = ".", decimal.mark = ",")',
    '',
    '  tabla_catalogo <- data.frame(',
    '    metrica = c("Nº de ASVs",',
    '                "Lecturas totales",',
    '                "Lecturas por ASV (mediana)",',
    '                "% de ASVs con 10 o más lecturas"),',
    '    valor   = c(entero(catalogo[["nASVs"]]),',
    '                entero(catalogo[["lecturas"]]),',
    '                decimal(catalogo[["medianaASV"]]),',
    '                paste0(decimal(catalogo[["pctASV10"]]), " %")),',
    '    stringsAsFactors = FALSE',
    '  )',
    '',
    '  if (!is.null(datosInforme$resumenQuimeras)) {',
    '    quimeras <- datosInforme$resumenQuimeras',
    '    tabla_catalogo <- rbind(tabla_catalogo, data.frame(',
    '      metrica = c("ASVs eliminadas como quiméricas",',
    '                  "Lecturas conservadas tras eliminar quimeras"),',
    '      valor   = c(paste0(entero(quimeras[["nASVsQuimeras"]]), " (",',
    '                         decimal(quimeras[["pctASVsQuimeras"]]), " %)"),',
    '                  paste0(decimal(quimeras[["pctLecturasConservadas"]]), " %")),',
    '      stringsAsFactors = FALSE))',
    '  }',
    '  colnames(tabla_catalogo) <- c("Métrica", "Valor")',
    '',
    '  kable(tabla_catalogo, align = c("l", "r")) %>%',
    '    kable_styling(bootstrap_options = c("striped", "hover", "condensed"),',
    '                  full_width = FALSE, position = "center")',
    '}',
    '```',
    '',
    '```{r catalogo-quimeras-nota, results = "asis"}',
    'if (datos_ok && !is.null(datosInforme$tabla_a)) {',
    '  if (!is.null(datosInforme$resumenQuimeras)) {',
    '    cat("*Las dos últimas filas indican qué parte de las ASVs se descartó por quimérica y qué porcentaje de lecturas se conservó.*")',
    '  } else {',
    '    cat("*Resumen de quimeras no disponible: falta la tabla de secuencias previa.*")',
    '  }',
    '}',
    '```',
    '',
    '## Distribución de longitudes',
    '',
    'Longitud de los amplicones ensamblados y su peso en lecturas.',
    'La línea discontinua marca la longitud modal.',
    '',
    '```{r longitudes-grafico, fig.width = 8, fig.height = 4}',
    'if (!datos_ok || is.null(datosInforme$tabla_b)) {',
    '  cat("Distribución de longitudes no disponible. Ejecuta `extraerDatos()` antes de generar el informe.")',
    '} else {',
    '  longitudes <- datosInforme$tabla_b',
    '  moda <- datosInforme$modaL',
    '',
    '  p <- ggplot(longitudes, aes(x = longitud, y = nASVs)) +',
    '    geom_col(fill = "steelblue", width = 0.8) +',
    '    geom_vline(xintercept = moda, linetype = "dashed", colour = "firebrick") +',
    '    annotate("text", x = moda, y = Inf, label = paste0(moda, " pb"),',
    '             colour = "firebrick", hjust = -0.15, vjust = 1.5, size = 3.5) +',
    '    scale_x_continuous(breaks = function(x) unique(floor(pretty(x)))) +',
    '    labs(x = "Longitud del amplicón (pb)", y = "Nº de ASVs") +',
    '    theme_minimal(base_size = 12)',
    '  print(p)',
    '}',
    '```',
    '',
    '```{r longitudes-tabla}',
    'if (datos_ok && !is.null(datosInforme$tabla_b)) {',
    '  tabla_longitudes <- datosInforme$tabla_b',
    '  colnames(tabla_longitudes) <- c("Longitud (pb)", "Nº de ASVs", "% de ASVs",',
    '                                  "Nº de lecturas", "% de lecturas")',
    '',
    '  datatable(tabla_longitudes, rownames = FALSE,',
    '            options = list(pageLength = 15, scrollX = TRUE)) %>%',
    '    formatCurrency(columns = c("Nº de ASVs", "Nº de lecturas"),',
    '                   currency = "", mark = ".", digits = 0) %>%',
    '    formatRound(columns = c("% de ASVs", "% de lecturas"),',
    '                digits = 2, mark = "", dec.mark = ",")',
    '}',
    '```',
    '',
    '## Resumen por muestra',
    '',
    'Profundidad de secuenciación y de la riqueza observada (nº de ASVs distintas) por muestra.',
    '',
    '```{r resumen-muestras-tabla}',
    'if (!datos_ok || is.null(datosInforme$tabla_c)) {',
    '  cat("Resumen por muestra no disponible. Ejecuta `extraerDatos()` antes de generar el informe.")',
    '} else {',
    '  resumen <- datosInforme$tabla_c',
    '',
    '  entero <- function(x) formatC(x, format = "f", digits = 0, big.mark = ".")',
    '',
    '  tabla_resumen <- data.frame(',
    '    metrica = c("Profundidad (lecturas/muestra)",',
    '                "Riqueza observada (ASVs/muestra)"),',
    '    mediana = c(entero(resumen[["profundidad_mediana"]]), entero(resumen[["riqueza_mediana"]])),',
    '    minimo = c(entero(resumen[["profundidad_min"]]), entero(resumen[["riqueza_min"]])),',
    '    maximo = c(entero(resumen[["profundidad_max"]]), entero(resumen[["riqueza_max"]])),',
    '    stringsAsFactors = FALSE',
    '  )',
    '  colnames(tabla_resumen) <- c("Métrica", "Mediana", "Mínimo", "Máximo")',
    '',
    '  kable(tabla_resumen, align = c("l", "r", "r", "r")) %>%',
    '    kable_styling(bootstrap_options = c("striped", "hover", "condensed"),',
    '                  full_width = FALSE, position = "center")',
    '}',
    '```',
    '',
    '```{r resumen-muestras-grafico, fig.width = 8, fig.height = 2.2}',
    'if (datos_ok && !is.null(datosInforme$riquezaMuestra)) {',
    '  datosRiqueza <- datosInforme$riquezaMuestra',
    '',
    '  p <- ggplot(datosRiqueza, aes(x = riqueza, y = "")) +',
    '    geom_boxplot(fill = "steelblue", width = 0.4,',
    '                 outlier.colour = "firebrick", outlier.size = 1.8) +',
    '    labs(x = "Riqueza observada (nº de ASVs)", y = NULL) +',
    '    theme_minimal(base_size = 12) +',
    '    theme(axis.text.y = element_blank(),',
    '          axis.ticks.y = element_blank(),',
    '          panel.grid.major.y = element_blank())',
    '  print(p)',
    '}',
    '```',
    '',
    '---',
    '',
    '# Asignación taxonómica',
    '',
    '## Cobertura de la asignación',
    '',
    'Porcentaje de ASVs con etiqueta taxonómica en cada rango. Baja a medida que aumenta el detalle.',
    '',
    '```{r cobertura-taxonomica}',
    'if (!datos_ok || is.null(datosInforme$tabla_d)) {',
    '  cat("Cobertura de la asignación no disponible. Ejecuta `extraerDatos()` con el objeto de taxonomía antes de generar el informe.")',
    '} else {',
    '  cobertura <- datosInforme$tabla_d',
    '',
    '  rangos <- c(Kingdom = "Reino", Domain = "Dominio",',
    '              Phylum = "Filo", Class = "Clase",',
    '              Order = "Orden", Family = "Familia",',
    '              Genus = "Género", Species = "Especie")',
    '',
    '  etiquetas <- unname(rangos[cobertura$rango])',
    '  sin_traducir <- is.na(etiquetas)',
    '  etiquetas[sin_traducir] <- cobertura$rango[sin_traducir]',
    '',
    '  entero <- function(x) formatC(x, format = "f", digits = 0, big.mark = ".")',
    '  decimal <- function(x) formatC(x, format = "f", digits = 1,',
    '                                 big.mark = ".", decimal.mark = ",")',
    '',
    '  tabla_cobertura <- data.frame(',
    '    nivel = etiquetas,',
    '    asignadas = entero(cobertura$nASVs),',
    '    pct = paste0(decimal(cobertura$pctASVs), " %"),',
    '    stringsAsFactors = FALSE',
    '  )',
    '  colnames(tabla_cobertura) <- c("Nivel taxonómico", "ASVs asignadas", "% de ASVs")',
    '',
    '  kable(tabla_cobertura, align = c("l", "r", "r")) %>%',
    '    kable_styling(bootstrap_options = c("striped", "hover", "condensed"),',
    '                  full_width = FALSE, position = "center")',
    '}',
    '```',
    '',
    '## Composición taxonómica',
    '',
    '```{r composicion-intro, results = "asis"}',
    'if (datos_ok && !is.null(datosInforme$tabla_e)) {',
    '  param <- datosInforme$parametrosComposicion',
    '',
    '  cat(paste0(',
    '    "Abundancia relativa media de cada taxón por grupo y rango. ",',
    '    "Se muestran los ", param[["maxTaxones"]], " más abundantes; el resto se agrupa en *Otros* ",',
    '    "(entre paréntesis, cuántos taxones incluye) y las lecturas sin asignar aparecen como *No asignado*. ",', 
    '    "Los porcentajes de las tablas se redondean a un decimal (*< 0,1* si el valor es menor de 0,05), ",',
    '    "por lo que pueden no sumar exactamente el 100 %.\\n\\n"))',
    '',
    '  cat("Nomenclatura de SILVA v138.2.\\n\\n")',
    '',
    '  cat("Esta sección es descriptiva; las diferencias entre grupos se contrastan en el análisis de diversidad.\\n\\n")',
    '',
    '  excluidas <- c()',
    '  if (param[["excluidasVacias"]] > 0) {',
    '    excluidas <- c(excluidas, sprintf("%d sin lecturas", as.integer(param[["excluidasVacias"]])))',
    '  }',
    '  if (param[["excluidasSinGrupo"]] > 0) {',
    '    excluidas <- c(excluidas, sprintf("%d sin etiqueta de grupo", as.integer(param[["excluidasSinGrupo"]])))',
    '  }',
    '  if (length(excluidas) > 0) {',
    '    cat(sprintf("*Muestras excluidas: %s.*\\n\\n", paste(excluidas, collapse = "; ")))',
    '  }',
    '}',
    '```',
    '',
    '```{r composicion-bloques, results = "asis", fig.width = 9, fig.height = 4.5}',
    'if (!datos_ok || is.null(datosInforme$tabla_e)) {',
    '  cat("Composición taxonómica no disponible. Ejecuta `extraerDatos()` con el objeto de taxonomía antes de generar el informe.")',
    '} else {',
    '  composicion <- datosInforme$tabla_e',
    '',
    '  rangos <- c(Kingdom = "Reino", Domain = "Dominio",',
    '              Phylum = "Filo", Class = "Clase",',
    '              Order = "Orden", Family = "Familia",',
    '              Genus = "Género", Species = "Especie")',
    '',
    '  decimal <- function(x) formatC(x, format = "f", digits = 1,',
    '                                 big.mark = ".", decimal.mark = ",")',
    '  formatoAbundancia <- function(x) ifelse(x > 0 & x < 0.05, "< 0,1", decimal(x))',
    '',
    '  paleta <- RColorBrewer::brewer.pal(12, "Paired")',
    '  grises <- c("Otros" = "#8C8C8C", "No asignado" = "#CFCFCF")',
    '',
    '  for (rango in unique(composicion$rango)) {',
    '    bloque <- composicion[composicion$rango == rango, ]',
    '    bloque <- bloque[order(bloque$orden), ]',
    '',
    '    titulo <- if (!is.na(rangos[rango])) rangos[[rango]] else rango',
    '    cat("\\n\\n### ", titulo, "\\n\\n", sep = "")',
    '',
    '    grupos <- unique(bloque$grupo)',
    '    nGrupo <- bloque$n[match(grupos, bloque$grupo)]',
    '    etiquetaGrupo <- setNames(paste0(grupos, " (n = ", nGrupo, ")"), grupos)',
    '',
    '    niveles <- unique(bloque$taxon)',
    '    seleccionados <- unique(bloque$taxon[bloque$categoria == "seleccionado"])',
    '    colores <- c(setNames(paleta[seq_along(seleccionados)], seleccionados),',
    '                 grises[intersect(names(grises), niveles)])',
    '',
    '    etiquetasTaxon <- niveles',
    '    etiquetasTaxon[niveles == "Otros"] <- paste0("Otros (", bloque$nOtros[1], " taxones)")',
    '',
    '    bloque$taxon <- factor(bloque$taxon, levels = niveles)',
    '    bloque$grupoEje <- factor(etiquetaGrupo[bloque$grupo], levels = etiquetaGrupo)',
    '',
    '    p <- ggplot(bloque, aes(x = grupoEje, y = abundancia, fill = taxon)) +',
    '      geom_col(width = 0.6, position = position_stack(reverse = TRUE)) +',
    '      scale_fill_manual(values = colores, breaks = niveles, labels = etiquetasTaxon,',
    '                        guide = guide_legend(reverse = TRUE)) +',
    '      scale_y_continuous(limits = c(0, 100.5), breaks = seq(0, 100, 25),',
    '                         expand = c(0, 0)) +',
    '      labs(x = NULL, y = "Abundancia relativa media (%)", fill = titulo) +',
    '      theme_minimal(base_size = 12) +',
    '      theme(panel.grid.major.x = element_blank())',
    '    print(p)',
    '',
    '    tablaAncha <- data.frame(Taxon = etiquetasTaxon, stringsAsFactors = FALSE)',
    '    for (g in grupos) {',
    '      valores <- bloque[bloque$grupo == g, ]',
    '      tablaAncha[[etiquetaGrupo[[g]]]] <- formatoAbundancia(valores$abundancia[match(niveles, as.character(valores$taxon))])',
    '    }',
    '    colnames(tablaAncha)[1] <- "Taxón"',
    '',
    '    cat("\\n\\n")',
    '    cat(kable(tablaAncha, format = "html", align = c("l", rep("r", length(grupos)))) %>%',
    '          kable_styling(bootstrap_options = c("striped", "hover", "condensed"),',
    '                        full_width = FALSE, position = "center"))',
    '    cat("\\n\\n")',
    '  }',
    '}',
    '```',
    '',
    '---',
    '',
    paste0('*Informe generado automáticamente el ', fecha_informe, '*')
  )
  
  writeLines(contenido, archivoRmd)
  return(archivoRmd)  
}