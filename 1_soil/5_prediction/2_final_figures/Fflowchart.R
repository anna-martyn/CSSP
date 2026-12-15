# Loading packages and setting colours -----------------------------------------
pkg <- c(
  "ggplot2",
  "Gmisc",
  "grid",
  "svglite"
)
for(pk in pkg){
  library(pk, character.only = TRUE)
}

# Setting working directory to source file location
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
# Flowchart --------------------------------------------------------------------

# Defining a custom function to create a diamond shape, and defining the individual
# boxes and arrows for the flowchart
diamond_grob <- function(x = 0.5, y = 0.5, width = 1, height = 1, gp = gpar()){
  diamond_points <- matrix(
    c(0.5, 0, 1, 0.5, 0.5, 1, 0, 0.5),
    ncol = 2,
    byrow = TRUE
  )
  polygonGrob(
    x = diamond_points[, 1],
    y = diamond_points[, 2],
    default.units = "npc",
    gp = gp
  )
}

grid.newpage()

# Making boxes with text
train <- boxGrob(
  "Training\n Data",
  x = 0.55,
  y = 0.9,
  width = 0.175,
  height = 0.075,
  txt_gp = gpar(col = "black", fontsize = 6, family = "helvetica"),
  box_gp = gpar(fill = "#f5fbff", col = "#4881b3", lwd = 2)
)

test <- boxGrob(
  label = "Test Data",
  x = 0.28,
  y = 0.9,
  width = 0.2,
  height = 0.075,
  txt_gp = gpar(col = "black", fontsize = 6, family = "helvetica"),
  box_gp = gpar(fill = "#f5fbff", col = "#4881b3", lwd = 2)
)

mod1 <- boxGrob(
  label = "Model 1: \nPredicts NPK vs. non-NPK \nTrained on NPK, PK, and UF data",
  x = 0.28,
  y = 0.65,
  height = 0.1,
  width = unit(35, "mm"),
  txt_gp = gpar(col = "black", fontsize = 6, family = "helvetica"),
  box_gp = gpar(fill = "#f5fbff", col = "#4881b3", lwd = 2)
)

mod2 <- boxGrob(
  label = "Model 2: \nPredicts PK vs. UF \nTrained on PK and UF data",
  x = 0.78,
  y = 0.65,
  height = 0.1,
  width = unit(30, "mm"),
  txt_gp = gpar(col = "black", fontsize = 6, family = "helvetica"),
  box_gp = gpar(fill = "#f5fbff", col = "#4881b3", lwd = 2)
)

pred <- boxGrob(
  label = "Prediction on Test Data: \nNPK or non-NPK?",
  x = 0.28,
  y = 0.45,
  width = 0.35,
  height = 0.075,
  txt_gp = gpar(col = "black", fontsize = 6, family = "helvetica"),
  box_gp = gpar(fill = "#f5fbff", col = "#4881b3", lwd = 2)
)

# Using diamond_grob as the box_fn in boxGrob
diamond_box <- boxGrob(
  label = "NPK?",
  box_fn = diamond_grob,
  x = 0.28,
  y = 0.3,
  width = 0.2,
  height = 0.1,
  txt_gp = gpar(col = "black", fontsize = 6, family = "helvetica"),
  box_gp = gpar(fill = "#f5fbff", col = "#4881b3", lwd = 2)
)

pred2 <- boxGrob(
  label = "Prediction on Test Data: \nPK or UF?",
  x = 0.78,
  y = 0.3,
  width = 0.4,
  height = 0.1,
  txt_gp = gpar(col = "black", fontsize = 6, family = "helvetica"),
  box_gp = gpar(fill = "#f5fbff", col = "#4881b3", lwd = 2)
)

concl <- boxGrob(
  label = "Prediction \nconcluded",
  x = 0.78,
  y = 0.1,
  height = 0.1,
  txt_gp = gpar(col = "black", fontsize = 6, family = "helvetica"),
  box_gp = gpar(fill = "#f5fbff", col = "#4881b3", lwd = 2)
)

concl2 <- boxGrob(
  label = "Prediction \nconcluded",
  x = 0.28,
  y = 0.1,
  height = 0.1,
  txt_gp = gpar(col = "black", fontsize = 6, family = "helvetica"),
  box_gp = gpar(fill = "#f5fbff", col = "#4881b3", lwd = 2)
)

no <- boxGrob(
  label = "No",
  x = 0.45,
  y = 0.3,
  width = 0.05,
  txt_gp = gpar(col = "black", fontsize = 6, family = "helvetica"),
  box_gp = gpar(fill = "white", col = "white")
)

yes <- boxGrob(
  label = "Yes",
  x = 0.28,
  y = 0.22,
  height = 0.025,
  txt_gp = gpar(col = "black", fontsize = 6, family = "helvetica"),
  box_gp = gpar(fill = "white", col = "white")
)

# Printing boxes
train; test; mod1; mod2; pred; diamond_box; pred2; concl; concl2

# Making connections between boxes
## Custom arrow
custom_arrow <- arrow(type = "closed", length = unit(0.2, "cm"))

connect1 <- connectGrob(
  start = train,
  end = mod1,
  "N",
  "l",
  arrow_obj = custom_arrow
)

connect2 <- connectGrob(
  start = train,
  end = mod2,
  "N",
  "l",
  arrow_obj = custom_arrow
)

# Moving the vertical-to-horizontal break of the N-shaped connections upwards
break_shift <- unit(5, "mm")
connect1$y[2:3] <- connect1$y[2:3] + break_shift
connect2$y[2:3] <- connect2$y[2:3] + break_shift

connect3 <- connectGrob(
  start = mod1,
  end = pred,
  "vertical",
  arrow_obj = custom_arrow
)

connect4 <- connectGrob(start = test, end = pred, "Z", arrow_obj = custom_arrow)
x_coords <- attr(connect4, "line")$x
y_coords <- attr(connect4, "line")$y

# Adjusting end-points of Z-shaped connection
x_coords[2] <- x_coords[2] + unit(11.25, "mm")
x_coords[3] <- x_coords[3] + unit(11.25, "mm")
x_coords[4] <- coords(pred)$left + coords(pred)$width / 2
y_coords[3] <- y_coords[3] + unit(13, "mm")
y_coords[4] <- y_coords[4] + unit(13, "mm")

new_connection <- linesGrob(
  x = x_coords,
  y = y_coords,
  gp = gpar(fill = "black")
)

connect5 <- connectGrob(
  start = pred,
  end = diamond_box,
  "vertical",
  arrow_obj = custom_arrow
)
connect6 <- connectGrob(
  start = mod2,
  end = pred2,
  "vertical",
  arrow_obj = custom_arrow
)
connect7 <- connectGrob(
  start = diamond_box,
  end = pred2,
  type = "horizontal",
  arrow_obj = custom_arrow,
  lty_gp = gpar(col = "#e81313", fill = "#e81313")
)
connect8 <- connectGrob(
  start = diamond_box,
  end = concl2,
  type = "vertical",
  arrow_obj = custom_arrow,
  lty_gp = gpar(col = "#008a0e", fill = "#008a0e")
)
connect9 <- connectGrob(
  start = pred2,
  end = concl,
  "vertical",
  arrow_obj = custom_arrow
)

# Printing connections
## Note that end-points printed in the console of an IDE does not necessarily 
## reflect their positions in the final printed pdf file
connect1; connect2; connect3; grid.draw(new_connection); 
connect5; connect6; connect7; connect8; connect9
no; yes

flow_chart <- grid.grab()

ggsave(
  "Suppl_figure_X_flowchart.pdf",
  flow_chart,
  width = 75,
  height = 128,
  units = "mm"
)

ggsave(
  "Suppl_figure_X_flowchart.svg",
  flow_chart,
  width = 75,
  height = 128,
  units = "mm"
)

