library(shiny)

options(shiny.maxRequestSize = 50 * 1024^2) # 50MB

demo_file <- function()
    system.file("extdata", "CH505-gp160.fasta", package = "lassie")

shinyServer(function(input, output, session) {

    ## Which alignment to use: an upload takes precedence over the demo.
    chosenFile <- reactive({

        if (!is.null(input$aas_file$datapath))
            return(list(path = input$aas_file$datapath,
                        name = input$aas_file$name))

        if (isTRUE(input$demo_data))
            return(list(path = demo_file(), name = "CH505-gp160.fasta"))

        NULL
    })

    requireFile <- function() {
        validate(need(!is.null(chosenFile()),
            "Please select a protein alignment file, or check 'Use CH505 example data'."))
    }

    ## Read the alignment once, and report file/format problems in the
    ## interface rather than as a raw R error.
    alignment <- reactive({

        requireFile()
        f <- chosenFile()

        aln <- tryCatch(
            lassie::read.alignment.file(f$path, input$aln.format),
            error = function(e) e)

        if (inherits(aln, "error"))
            validate(need(FALSE, paste0("Could not read '", f$name, "' as ",
                input$aln.format, " - ", conditionMessage(aln))))

        validate(need(is.matrix(aln) && nrow(aln) > 0, paste0(
            "Could not read any sequences from '", f$name,
            "'.  Please check the file, and the Alignment Format setting under 'Show more options'.")))

        aln
    })

    ## Validate the timepoint-parsing settings against the sequence names.
    timepointParser <- reactive({

        aln <- alignment()
        sep <- as.character(input$tp.sep)
        pos <- suppressWarnings(as.numeric(input$tp.pos))

        validate(need(!is.na(pos) && pos >= 1,
            "Please give the field that contains the timepoint as a whole number of 1 or more."))

        # The reference sequence is used only for numbering and is
        # removed before timepoints are parsed, so its name is exempt.
        seq_names <- rownames(aln)[!grepl("HXB2", rownames(aln), ignore.case = TRUE)]

        validate(need(length(seq_names) > 0,
            "The alignment contains no sequences besides the reference sequence."))

        has_sep <- grepl(sep, seq_names, fixed = TRUE)

        validate(need(all(has_sep), paste0(
            "Please choose a different field separator; '", sep,
            "' does not occur in all sequence names, for example '",
            seq_names[which(!has_sep)[1]], "'.")))

        n_fields <- lengths(strsplit(seq_names, sep, fixed = TRUE))

        validate(need(all(n_fields >= pos), paste0(
            "Please choose a lower value for the timepoint field, or review your sequence names; '",
            seq_names[which(n_fields < pos)[1]], "' has fewer than ", pos, " fields.")))

        lassie::create.timepoint.parser(sep, pos)
    })

    swarmTools <- reactive({

        validate(need(input$tf_loss_when_up <= input$tf_loss_cutoff,
            "Please review your settings.\n'Order sites by when they first reach this % TF loss' cannot exceed 'Exclude sites with % peak TF loss below'."))

        parser <- timepointParser()

        S <- tryCatch(suppressMessages(suppressWarnings(
            lassie::swarmtools(aas_aln = alignment(),
                timepoints_parser = parser,
                pngs2o = isTRUE(input$map.pngs2o),
                tf_loss_cutoff = as.numeric(input$tf_loss_cutoff),
                frequency_when_up = as.numeric(input$tf_loss_when_up)))),
            error = function(e) e)

        if (inherits(S, "error"))
            validate(need(FALSE, conditionMessage(S)))

        S
    })

    selectedSites <- reactive({
        S <- swarmTools()
        validate(need(!is.null(S$selected_sites) && nrow(S$selected_sites) > 0,
            paste0("No site reaches ", input$tf_loss_cutoff,
                "% peak TF loss.  Please lower the cutoff.")))
        S
    })

    swarmSet <- reactive({

        S <- selectedSites()

        counts <- suppressWarnings(as.numeric(input$mv.count))
        validate(need(!is.na(counts) && counts >= 1,
            "Please give the minimum variant count as a whole number of 1 or more."))

        # NB: lassie::swarmset() cannot handle a single selected site.
        validate(need(nrow(S$selected_sites) > 1, paste0(
            "Only one site reaches ", input$tf_loss_cutoff,
            "% TF loss.  Selecting sequences needs at least two sites, so please lower the cutoff.")))

        SS <- tryCatch(suppressMessages(suppressWarnings(
                lassie::swarmset(S, min_counts = counts))),
            error = function(e) e)

        if (inherits(SS, "error"))
            validate(need(FALSE, paste("Could not select sequences:",
                conditionMessage(SS))))

        SS
    })

    output$nSelectedSites <- renderText({

        S <- selectedSites()

        paste0("The table below summarizes sites with no less than ",
            input$tf_loss_cutoff, "% TF loss.  There are ",
            nrow(S$selected_sites), " such sites among ",
            ncol(S$aas_aln), " aligned columns.")
    })

    observe({
        tf_cutoff <- input$tf_loss_cutoff
    	updateSliderInput(session, "tf_loss_when_up", max = tf_cutoff)
    })

    output$tabulateByTimepoint <- renderTable({

        S <- swarmTools()

        # S$n_per_timepoint is a named one-D vector i.e. table object;
        # transpose it to list all counts in one named row.
        as.data.frame(t(as.data.frame.vector(S$n_per_timepoint, optional = TRUE)),
            row.names = c('n'))
    })

    output$selectedSites <- DT::renderDT({
        selectedSites()$selected_sites
    })

    output$selectSequences <- renderTable({
        lassie::tabulate.swarmset(swarmSet())
    })

    output$showMessages <- renderTable({
        as.data.frame(swarmSet()$working_swarm$message, row.names = NULL)
    })

    output$showSummary <- renderText({
        paste("Selected", nrow(lassie::tabulate.swarmset(swarmSet())),
            "sequences to represent selected sites.")
    })

    output$downloadSelectedSites <- downloadHandler(
        filename = function() {
            paste0('lassie-sitelist-', Sys.Date(), '.txt')
        },
        content = function(file) {
            # NB: with row.names = TRUE the header needs col.names = NA,
            # or it is one field short and every column is mislabelled.
            write.table(selectedSites()$selected_sites, file,
                quote = FALSE, row.names = TRUE, col.names = NA)
        }
    )

    output$downloadSwarmsetNames <- downloadHandler(
        filename = function() {
            paste0('lassie-seqnames-', Sys.Date(), '.txt')
        },
        content = function(file) {
            write.table(capture.output(summary(swarmSet())),
                file, quote = FALSE, col.names = FALSE, row.names = FALSE)
        }
    )

    output$downloadSwarmsetSequences <- downloadHandler(
        filename = function() {
            paste0('lassie-sequences-', Sys.Date(), '.txt')
        },
        content = function(file) {
            write.table(lassie::export.swarmset(swarmSet()),
                file, quote = FALSE, col.names = FALSE, row.names = TRUE)
        }
    )

    output$downloadFastaSwarmsetSequences <- downloadHandler(
        filename = function() {
            paste0('lassie-sequences-', Sys.Date(), '.fasta')
        },
        content = function(file) {
            lassie::export.fasta.swarmset(swarmSet(), file)
        }
    )

    output$downloadSwarmsetConcatamers <- downloadHandler(
        filename = function() {
            paste0('lassie-concatamers-', Sys.Date(), '.txt')
        },
        content = function(file) {
            write.table(lassie::tabulate.swarmset(swarmSet()),
                file, quote = FALSE, col.names = FALSE)
        }
    )

    output$downloadSwarmsetLogos <- downloadHandler(

        filename = function() {
            # NB: png_print is a weblogo format name, not a file extension.
            paste0('lassie-swarmset-logos-', Sys.Date(), '.',
                ifelse(isTRUE(input$logo.stratify), "zip",
                    sub("_print$", "", input$logo.format)))
        },
        content = function(file) {

            tmp.file <- lassie::make.timepoint.logos(swarmSet(),
                sort_stacks = input$logo.sort,
                stratify = input$logo.stratify,
                dotify = input$logo.dotify,
                logo_format = input$logo.format)

            # weblogo can exit without writing anything, e.g. when a
            # format needs ghostscript (pdf, png, jpeg) or pdf2svg (svg)
            # and it is not installed.  Say so instead of sending an
            # empty file.
            if (is.null(tmp.file) || !all(file.exists(tmp.file)) ||
                    any(file.size(tmp.file) == 0))
                stop(paste0("No ", input$logo.format,
                    " logo was produced.  Logos need python3 and numpy; ",
                    "pdf, png and jpeg also need ghostscript, and svg needs pdf2svg.  ",
                    "Please see the 'Detailed Help' tab."))

            if (length(tmp.file) > 1 || isTRUE(input$logo.stratify)) {

                # NB: utils::zip() defaults to R_ZIPCMD, which is unset
                # in many installations, so name the program explicitly.
                zipcmd <- Sys.getenv("R_ZIPCMD", "")

                if (!nzchar(zipcmd))
                    zipcmd <- Sys.which("zip")

                if (!nzchar(zipcmd))
                    stop("Cannot make a zip archive: no 'zip' program was found on this system.  Please install zip, or uncheck 'Make one plot per timepoint'.")

                curr.dir <- setwd(dirname(tmp.file[1]))
                on.exit(setwd(curr.dir), add = TRUE)

                if (utils::zip(file, basename(tmp.file), zip = zipcmd) != 0)
                    stop("Could not make a zip archive of the logo plots.")

            } else {
                # NB: file.rename fails across file systems.
                if (!file.copy(tmp.file, file, overwrite = TRUE))
                    stop("Could not save the logo plot.")
            }
        }
    )

    output$downloadMessages <- downloadHandler(
        filename = function() {
            paste0('lassie-messages-', Sys.Date(), '.txt')
        },
        content = function(file) {
            write.table(as.data.frame(swarmSet()$working_swarm$message,
                    row.names = NULL),
                file, quote = FALSE, col.names = FALSE, row.names = FALSE)
        }
    )

})
